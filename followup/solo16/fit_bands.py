"""Price missing-edge wedges by bins of ab-1, with a pooled upper cutoff."""
from flex import Flex,load,write,real,dyad,Q,approx,cap_data,vector_data
from check_mid import endpoint,source,size
from assemble import PriceColumn,LongPrices
from blend import Bundle
from bands import lower,upper,profiles,windows
from pricing import solve
from envelope import upper as ceiling
from scipy.sparse import csr_matrix
from math import comb
from pathlib import Path
import numpy as np
import argparse

class BandFit(Flex):
    def long_rows(self,sub):
        e=self.e
        h=Q(self.w['h'])
        guard=Q(self.w['guard'])
        levels=list(map(Q,self.w['parts']))
        L=np.array(list(map(approx,e[:-1])))
        U=np.array(list(map(approx,e[1:])))
        low=min(b.k for b in self.blocks)
        n=max(b.k for b in self.blocks)-low
        def phi(j,a,b):
            X=1/(1+approx(b));Y=1/(1+approx(a))
            return np.array([sum(comb(j,r)*comb(n-j,i-r)*X**(j-r)*Y**r
                               for r in range(min(i,j)+1))/comb(n,i) for i in range(n+1)])
        Y=np.r_[L,U]
        x=1-.5*Y
        for b in self.blocks:
            b.long=[]
            b.P=b.full(b.raw(x))
            b.F=b.cone.f(x)*b.D[0]
        self.vlong=[]
        for a,w in zip(levels,levels[1:]):
            left=[lower(l,a) for l in e[:-1]]
            l=np.array(list(map(approx,left)))
            r=np.array([approx(upper(u,w)) for u in e[1:]])
            K=np.array([size(l,h,True) for l in left])*(1+approx(a))**(-low)
            self.vlong.extend(np.tile(u,2*(n+1)) for u in (l,r))
            for b in self.blocks:
                p=b.P.copy()
                p[:,1]-=.5*(1-(1+approx(a))**-b.k)*b.F
                A=p[None,:,:]*np.tile(K,2)[None,:,None]*phi(b.k-low,a,w)[:,None,None]
                b.long.append(np.tile(A.reshape(-1,b.n),(2,1)))
        self.vlong=np.concatenate(self.vlong)
        for b in self.blocks:b.long=np.vstack(b.long)
        self.guard=[]
        if h<guard:
            x=np.linspace(1-.5*U[-1],1-.5*L[0],12801)
            C=[]
            for b in self.blocks:
                p=b.full(b.raw(x))
                p[:,0]+=b.margin
                p[:,1]-=.5*(1-(1+approx(h))**-b.k)*b.cone.f(x)*b.D[0]
                C.append(p[None,:,:]*phi(b.k-low,h,guard)[:,None,None]*(7350/b.M)**2)
            self.guard=np.concatenate(C,axis=2)
        print('Blocks',len(self.blocks),sum(b.n for b in self.blocks),'long',len(self.vlong),
              'guard',len(self.guard),flush=True)

    def custom(self,h,d):
        add0=super().custom(h,d)
        def add(z,apply):
            count=add0(z,apply)
            for A in self.guard:
                if z is None:rows=A[::80]
                else:
                    err=A@z[d+1:]
                    rows=A[(err>1.e-7)&(err>=np.r_[-np.inf,err[:-1]])&(err>=np.r_[err[1:],-np.inf])]
                n=len(rows)
                if n and apply:
                    M=csr_matrix(rows/np.max(abs(rows),axis=1)[:,None])
                    h.addRows(n,np.full(n,-np.inf),np.zeros(n),M.nnz,M.indptr[:-1],M.indices+d+1,M.data)
                count+=n
            return count
        return add

def items_for(rows):
    grouped={}
    items=[]
    for r in rows:
        key=r['cap']['s0_hex'],r['power'],tuple(r.get('vector',())),r['scale'],tuple(r['a'])
        if key not in grouped:grouped[key]=[r,Q(0)]
        grouped[key][1]+=Q(r['alpha'])
    for row,total in grouped.values():
        cap=row['cap']
        k=row['power'];s=Q(row['scale']);a=list(map(Q,row['a']))
        raw=cap_data(cap,k,Q(row['self_shift']),s,a)
        p,f=vector_data(row,cap,s,a,*raw)[:2]
        items.append((k,total,p,f))
    return items

class Price(LongPrices):
    def __init__(self,w):
        t=windows(Q(w['h']),list(map(Q,w['edges'])),list(map(Q,w['parts'])),[list(map(Q,r)) for r in w['fees']])
        u=list(t)
        L,U,C=np.array([[approx(v) for v in x] for x in u]+[[1.54,1.55,0]]).T
        self.knots=np.unique(np.r_[L,U])
        mid=(self.knots[1:]+self.knots[:-1])*.5
        self.segment=np.zeros(len(mid)+2)
        I,J=np.searchsorted(mid,L),np.searchsorted(mid,U)
        for i,j,cost in zip(I,J,C):
            self.segment[i+1:j+1]=np.maximum(self.segment[i+1:j+1],cost)
        self.maxv=U.max()+1.e-5

def table(w,rows,sub):
    orig=list(map(Q,w['edges']))
    edges=[l+(r-l)*i/sub for l,r in zip(orig,orig[1:]) for i in range(sub)]+[orig[-1]]
    h=Q(w['h'])
    tables=[]
    for a,b,pp in profiles(items_for(rows),h,Q(w['guard']),edges,list(map(Q,w['parts']))):
        fees=[]
        for l,r in zip(edges,edges[1:]):
            val=max(ceiling(g,1-r/2,1-l/2) for g in pp)
            fees.append(max(Q(0),Q((val*10**10).floor()+1,10**10)))
        print('Range',approx(a),approx(b),'positive',sum(x>0 for x in fees),
              'total',approx(sum(fees)/sub),flush=True)
        tables.append(list(map(str,fees)))
    return dict(edges=list(map(str,edges)),h=str(h),fees=tables,projected=True,parts=w['parts'],guard=w['guard'])

def pack(w,sub=2,d=121,s=18.8,margin=2e-8,show=False):
    base=source()
    rows=[dict(row,alpha=str(Q((Q(row['alpha'])*2**82).floor(),2**82))) for row in w['caps']]
    rows=[r for r in rows if Q(r['alpha'])>0]
    meta=table(w,rows,sub)
    prices=Price(meta)
    cols=[PriceColumn(row,base,prices) for row in rows]
    costs=[Q(row['alpha'])*Q(row['M'])**2 for row in rows]
    cuts=np.r_[prices.knots,[c.T for c in cols],[c.B for c in cols]]
    val,z,dual=solve([Bundle(cols,costs)],d=d,s=s,maxv=prices.maxv,extra=cuts,points=6401,margin=margin,show=show)
    if show:print(dual,flush=True)
    weight=dyad(z[-1])
    lag=list(map(dyad,z[:-1]))
    for row in rows:row['alpha']=str(Q(row['alpha'])*weight/sum(costs))
    density=endpoint(dyad(s),lag,weight)
    up=Q((density*10**15).floor()+1,10**15)
    print("Proposed",format(approx(up),'.15f'),flush=True)
    return dict(meta,caps=rows,s0=str(dyad(s)),laguerre=list(map(str,lag)),upper=str(up))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('base',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--sub',type=int,default=1)
    p.add_argument('--final',type=int,default=2)
    p.add_argument('--degree',type=int,default=121)
    p.add_argument('--scale',type=float,default=18.8)
    p.add_argument('--harmonics',type=int,default=12)
    p.add_argument('--trim',type=float,default=2e-6)
    p.add_argument('--margin',type=float,default=2e-8)
    p.add_argument('--slack',type=float,default=1.5e-5)
    p.add_argument('--h',type=Q,default=Q(1,100))
    p.add_argument('--guard',type=Q,default=Q(3,25))
    p.add_argument('--parts',type=int,default=3)
    p.add_argument('--expo',type=int,default=1)
    p.add_argument('--fixed',action='store_true')
    p.add_argument('--show',action='store_true')
    a=p.parse_args()
    w=load(a.base)
    if not a.fixed:
        w.update(h=str(a.h),guard=str(a.guard),parts=[str(a.h*Q(i,a.parts)**a.expo) for i in range(a.parts+1)])
        sol=BandFit(w,a.sub,a.show,a.harmonics,a.slack)
        z=sol.optimize(a.degree,a.scale,a.margin)
        w=sol.finish(z,a.degree,a.trim)
        write(w,a.out.with_suffix('.draft.json'))
    if a.final:
        new=pack(w,sub=a.final,d=a.degree,s=a.scale,margin=a.margin,show=a.show)
        write(new,a.out)
