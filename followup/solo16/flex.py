"""Joint fit of radial data, angular harmonic coefficients and layer prices.

Each block is a fixed projected Gram kernel. Keep a single tangent for
all its harmonic extensions. The constraints used to *fit* are finite
samples and conservative linearizations. Only the exact checks in
check_mid.py and cross_mid.py certify the result.
"""
from joint import Joint,Q,approx,dyad,load,write,blend
from edge_tensor import BoundaryCone
from check_mid import gegen,cap_data,cap_signs,vector_data
from layer_sign import signs
from scipy.sparse import csr_matrix
from math import comb
from pathlib import Path
import numpy as np
import argparse

def real(v):
    return np.array([approx(Q(t)) for t in v])

def rescale(layer,t):
    new=layer.copy()
    for name in ('mixed','outer'):
        new[name]=[str(t*Q(x)) for x in new[name]]
    return new

class Block:
    def __init__(self,rows,hd,margin,inner=18):
        row=self.row=rows[0]
        self.layers=[r['layer'] for r in rows if 'layer' in r]
        assert 'vector' not in row
        a=real(row['a'])
        self.hd=hd=max(hd,np.max(np.flatnonzero(a>1.e-10),initial=0)+1)
        self.n=n=hd+2+len(self.layers)
        self.a=a=np.r_[a,np.zeros(hd)][:hd]
        self.D=D=np.r_[approx(Q(row['scale'])),np.maximum(2.,a)]
        self.orig=np.r_[1.,1.,a/D[1:]]
        self.cone=c=BoundaryCone(row,max(hd,len(row['cap']['a'])))
        self.T=c.t
        self.k=c.k
        self.N=c.trace*D[0]
        self.A=c.G0*float(c.shift*(2-c.shift))*D[0]
        self.J=c.G0*float(c.shift**2)*D[0]
        self.eta=np.array([approx(Q(z['mixed'][0])) for z in self.layers])
        self.mass=np.array([sum(real(z['outer'])) for z in self.layers])
        self.B=np.array([approx(Q(z['B'])) for z in self.layers])
        self.margin=margin
        self.inner=inner
        self.M=np.mean([approx(Q(r['M'])) for r in rows])

    def raw(self,x):
        return self.cone.raw(x)[:,:self.hd+1]*self.D

    def full(self,r):
        return np.c_[np.ones(len(r)),r,np.zeros((len(r),len(self.layers)))]

    def restrictions(self,L,R,h):
        c=self.cone
        fixed=[]
        init=[]; exchange=[]
        if self.layers:
            # b=sum v. Both layer polynomials are scaled by b/x.
            # PSD requires a_j*x >= b*max(h_j^2/m_j).
            psd=np.zeros(self.hd+2)
            psd[:2]=1
            for z in self.layers:
                H,M=real(z['mixed']),real(z['outer'])
                b=np.divide(H**2,M,out=np.zeros_like(M),where=M>0)
                assert np.max(b[self.hd+1:],initial=0.)<1e-14
                t=min(len(b)-1,self.hd)
                psd[2:t+2]=np.maximum(psd[2:t+2],b[1:t+1]/self.D[1:t+1])
            F=np.c_[-np.eye(len(psd)),np.tile(psd[:,None],(1,len(self.layers)))]
            fixed.append(F[psd>0])
        else:fixed.append(np.zeros((0,self.n)))
        x=np.linspace(-1,.5,19001)
        x=np.unique(np.r_[x,1-L/2,1-R/2])
        y=2*(1-x)
        A=self.full(self.raw(x))
        A[:,0]+=self.margin
        theta=.5*(1-(1+h)**-self.k)
        mask=(y>L+1.e-13)&(y<R-1.e-13)
        A[mask,1]-=theta*c.f(x[mask])*self.D[0]
        init.append(A[np.unique(np.r_[np.arange(0,len(x),80),len(x)-1,np.flatnonzero(abs(y-L)<1.e-12),
                                           np.flatnonzero(abs(y-R)<1.e-12)])])
        exchange.append(A)
        # Reuse a sufficient mixed-triangle condition by comparing the
        # new p and f with b/x times the old pair. It is conservative.
        if self.layers:
            u=np.linspace(1-self.B.max()/2,.5,3201)
            A=self.full(self.raw(u))
            A[:,-len(self.layers):]=-(A[:,:len(self.orig)]@self.orig)[:,None]
            init.append(A[::64])
            exchange.append(A)
        A=c.cyc(self.inner)[:,:self.hd+1]*self.D
        A=self.full(A)
        A[:,0]+=self.margin
        # Boundary-cone rows are the final 4*deg+6*k+1 rows.
        tail=4*max(len(self.row['cap']['a']),self.hd)+6*self.k+1
        init.extend([A[:-tail:25],A[-tail::5],A[-1:]])
        exchange.append(A)
        self.initial=np.vstack(init)
        self.fixed=np.vstack(fixed)
        self.exchange=exchange

    def add(self,h,matrix):
        if not len(matrix):return 0
        # Local rows have only a few nonzero entries.
        A=csr_matrix(matrix/np.maximum(np.max(abs(matrix),axis=1),1)[:,None])
        n=len(matrix)
        h.addRows(n,np.full(n,-np.inf),np.zeros(n),A.nnz,A.indptr[:-1],A.indices+self.start,A.data)
        return n

    def wanted(self,z):
        if z[0]<5.e-8:return []
        out=[]
        for A in self.exchange:
            e=A@z
            ids=np.flatnonzero(e>np.maximum(1.e-8,1.e-6*z[0]))
            if len(ids)>18:
                peaks=(e>=np.r_[-np.inf,e[:-1]])&(e>=np.r_[e[1:],-np.inf])
                ids=ids[peaks[ids]]
                ids=ids[np.argsort(-e[ids])[:18]]
            if len(ids):out.append(A[ids])
        return np.vstack(out) if out else []

    def allowance(self,v):
        q=(v<self.T-1.e-10)*v**-self.k
        X=(2*self.M-q)*q
        Y=(-self.N+(self.A+self.J*q)*(1-q))*q
        H=-q[:,None]**2*self.D[None,1:]
        Z=(v[:,None]>=self.T-1.e-10)&(v[:,None]<self.B-1.e-10)
        return np.c_[X,Y,H,Z*(2*self.M*self.eta-self.mass)]/self.M**2

    def rows(self,z,trim,safety):
        if z[0]<=trim:return []
        u=np.maximum(z,0)/z[0]
        r=self.row
        lam=Q(r['self_shift'])
        b=Q(round(1e6*self.M),10**6)
        g=dyad(u[1])*Q(r['scale'])
        a=list(map(lambda x:str(dyad(x)),u[2:self.hd+2]*self.D[1:]))
        w=dict(r,scale=str(g),a=a,M=str(b),
               vector=[str(lam*y(1)) for y in gegen(16,r['cap']['d_bv'])])
        w.pop('layer',None)
        cost=dyad(z[0])/b**2
        v=z[self.hd+2:]
        keep=v>trim
        norm=v[keep].sum()
        rho=dyad(min(norm/z[0],1.,u[1])*safety)
        for t,layer in zip(keep,self.layers):
            if not t:continue
            for aa,hh,mm in zip(a,layer['mixed'][1:],layer['outer'][1:]):
                if Q(hh):rho=min(rho,Q(aa)*Q(mm)/Q(hh)**2)
        print('Block',round(self.T,6),'x',round(z[0],7),'shift',round(u[1],6),'rho',approx(rho),flush=True)
        if rho<Q(1,10**6):return [dict(w,alpha=str(cost))]
        return [dict(w,alpha=str(cost*dyad(vv/norm)),layer=rescale(layer,rho))
                for layer,vv,t in zip(self.layers,v,keep) if t]

class Flex(Joint):
    def __init__(self,w,sub=1,show=False,hd=10,margin=2.e-5):
        self.w=w
        self.show=show
        self.blocks=[]
        groups={}
        for row in w['caps']:
            key=row['scale'],tuple(row['a']),row['power'],row['self_shift'],row['cap']['s0_hex']
            groups.setdefault(key,[]).append(row)
        e=list(map(Q,w['edges']))
        h=Q(w['h'])
        E=[l+(r-l)*i/sub for l,r in zip(e[:-1],e[1:]) for i in range(sub)]+[e[-1]]
        self.e=E
        for rows in groups.values():
            block=Block(rows,hd,margin)
            block.restrictions(approx(e[0]),approx(e[-1]),approx(Q(w.get("guard",w["h"]))))
            self.blocks.append(block)
        self.cuts=np.unique(np.concatenate([np.r_[1.,b.T,b.B] for b in self.blocks]))
        self.long_rows(sub)

    def long_rows(self,sub):
        e=self.e
        h=Q(self.w['h'])
        from check_mid import size,reach
        L=np.array(list(map(approx,e[:-1])))
        U=np.array(list(map(approx,e[1:])))
        K=np.array([size(l,h,True) for l in e[:-1]])
        right=np.array([approx(reach(r,h)) for r in e[1:]])
        low=min(b.k for b in self.blocks)
        n=max(b.k for b in self.blocks)-low
        t=1/(1+approx(h))
        self.vlong=np.concatenate([np.tile(v,2*(n+1)) for v in (L,right)])
        for b in self.blocks:
            j=b.k-low
            phi=np.array([sum(comb(j,r)*comb(n-j,i-r)*t**(j-r) for r in range(min(i,j)+1))/comb(n,i)
                           for i in range(n+1)])
            Y=np.r_[L,U]
            P=b.full(b.raw(1-.5*Y))
            A=(np.tile(K,2)[:,None]*P)[None,:,:]*phi[:,None,None]
            b.long=np.tile(A.reshape(-1,b.n),(2,1))
        print('Blocks',len(self.blocks),sum(b.n for b in self.blocks),'long',len(self.vlong),flush=True)

    def linear_terms(self):
        price=np.concatenate([np.r_[1.,np.zeros(b.n-1)] for b in self.blocks])
        return price,np.column_stack([b.long/b.M**2 for b in self.blocks])

    def custom(self,h,d):
        k=d+1
        for b in self.blocks:
            b.start=k
            b.sl=slice(k,k+b.n)
            b.add(h,b.fixed)
            k+=b.n
        def add(z,apply):
            n=0
            for b in self.blocks:
                m=b.initial if z is None else b.wanted(z[b.sl])
                if apply:b.add(h,m)
                n+=len(m)
            if self.show:print('angular add',n,flush=True)
            return n
        return add

    def allowance(self,v):
        return np.column_stack([b.allowance(v) for b in self.blocks])

    def finish(self,z,d,trim=2.e-6,safety=.9999):
        rows=[r for b in self.blocks for r in b.rows(z[b.sl],trim,safety)]
        return dict(self.w,caps=rows)

def validate(w):
    seen=set()
    for r in w['caps']:
        cap=r['cap']
        k=r['power']
        a=list(map(Q,r['a']))
        s=Q(r['scale'])
        p,f,c,T,N,A=cap_data(cap,k,Q(r['self_shift']),s,a)
        p,f,c,T,N,A,J=vector_data(r,cap,s,a,p,f,c,T,N,A)
        if r['scale'] not in seen:
            print('Testing',approx(T),approx(N),approx(A/N),approx(J/N),flush=True)
            print(cap_signs(p,f,c,T,k,Q(w['h']),list(map(Q,w['edges'])),[]),flush=True)
            seen.add(r['scale'])
        if 'layer' in r:signs(r['layer'],a,p,f,k,T)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('base',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--sub',type=int,default=1)
    p.add_argument('--final',type=int,default=5)
    p.add_argument('--degree',type=int,default=121)
    p.add_argument('--scale',type=float,default=18.8)
    p.add_argument('--harmonics',type=int,default=10)
    p.add_argument('--trim',type=float,default=2e-6)
    p.add_argument('--margin',type=float,default=2e-8)
    p.add_argument('--slack',type=float,default=2e-5)
    p.add_argument('--h',type=Q)
    p.add_argument('--skip',action='store_true')
    p.add_argument('--show',action='store_true')
    a=p.parse_args()
    w=load(a.base)
    if a.h is not None:w['h']=str(a.h)
    sol=Flex(w,a.sub,a.show,a.harmonics,a.slack)
    z=sol.optimize(a.degree,a.scale,a.margin)
    w0=sol.finish(z,a.degree,a.trim)
    write(w0,a.out.with_suffix('.draft.json'))
    if not a.skip:validate(w0)
    if a.final:
        new=blend(w0,sub=a.final,d=a.degree,s=a.scale,margin=a.margin,show=a.show)
        write(new,a.out)
