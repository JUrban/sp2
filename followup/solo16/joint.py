"""Numerical 16D pricing with explicit long-edge constraints and individual angular weights.

The exact table and radial witness are regenerated in blend.py. Mesh values
in this search never count as a certificate.
"""
import numpy as np
from pathlib import Path
from math import comb,factorial
from pricing import radial,dyad,Q,load
from check_mid import approx,source,size,reach
from extension import setup
from assemble import PriceColumn
from gather import screen,write
from blend import blend
import highspy
import argparse
import time

class Joint:
    def __init__(self,w,rows,sub=1,show=False):
        self.w=w
        self.show=show
        self.rows=rows
        self.cols=[]
        cases={}
        ix=[]
        base=source()
        no=lambda x:np.zeros_like(x)
        for row in rows:
            key=row['scale'],tuple(row['a']),tuple(row.get('vector',()))
            if key not in cases:cases[key]=(len(cases),setup(row))
            ix.append(cases[key][0])
            self.cols.append(PriceColumn(row,base,no))
        self.ix=np.array(ix)
        self.groups=[v for _,v in cases.values()]
        self.T=np.array([c.T for c in self.cols])
        self.B=np.array([c.B for c in self.cols])
        self.M=np.array([approx(c.Mexact) for c in self.cols])
        self.gamma=np.array([c.gamma for c in self.cols])
        self.N=np.array([c.M for c in self.cols])
        self.J=np.array([c.surplus for c in self.cols])
        self.k=np.array([c.k for c in self.cols])
        self.eta=np.array([c.eta for c in self.cols])
        self.norm=np.array([c.norm for c in self.cols])
        self.cuts=np.unique(np.r_[1.,self.T,self.B])
        print('Angular records',len(self.cols),'distinct',len(self.groups),'jumps',len(self.cuts),flush=True)
        self.long_rows(sub)

    def long_rows(self,sub):
        e=list(map(Q,self.w['edges']))
        h=Q(self.w['h'])
        E=[l+(r-l)*i/sub for l,r in zip(e[:-1],e[1:]) for i in range(sub)]+[e[-1]]
        self.e=E
        L=np.array(list(map(approx,E[:-1])))
        U=np.array(list(map(approx,E[1:])))
        K=np.array([size(l,h,True) for l in E[:-1]])
        right=np.array([approx(reach(r,h)) for r in E[1:]])
        k=np.array([c['k'] for c in self.groups])
        k-=k.min()
        n=max(k)
        t=1/(1+approx(h))
        # Bernstein coefficients in t. Keep all signs, with the cap weights
        # and a common center count applied only after taking a linear sum.
        phi=np.array([[sum(comb(j,r)*comb(n-j,i-r)*t**(j-r) for r in range(min(i,j)+1))/comb(n,i)
                       for j in k] for i in range(n+1)])
        Y=np.stack([L,U])
        P=np.stack([g['p'](1-.5*Y) for g in self.groups],axis=-1)
        G=K[None,None,:,None]*P[:,None,:,:]*phi[None,:,None,:]
        G=G.reshape((-1,len(k)))
        keep=(G.max(axis=1)>-1e-4)
        self.vlong=np.stack([np.tile(x,len(keep)//len(L))[keep] for x in (L,right)]).ravel()
        self.G=np.tile(G[keep],(2,1))
        print('Long-edge pilot',len(self.vlong),'tests',flush=True)

    def allowance(self,v):
        x=v[:,None]
        q=x**(-self.k)
        q*=x<self.T-1e-10
        active=(x>=self.T-1e-10)&(x<self.B-1e-10)
        num=(2*self.M-self.N)*q+self.N*(self.gamma+self.J*q)*q*(1-q)
        return (num+active*(2*self.M*self.eta-self.norm))/self.M**2

    def linear_terms(self):
        return np.ones(len(self.cols)),self.G[:,self.ix]/self.M**2

    def custom(self,h,d):
        return None

    def optimize(self,d=121,s=18.8,margin=2e-8,steps=32):
        start=time.time()
        sign=(-1.)**np.arange(d+1)
        price,G=self.linear_terms()
        m=len(price)
        obj=np.r_[np.ones(d+1),price]
        n=d+1+m
        limit=4*d+90
        xd=s*self.cuts
        vmax=self.cuts[-1]
        def mat(x,plus=None):
            A=radial(d,x)
            A[x<=0]*=-sign
            layer=np.zeros((len(x),m))
            if plus is None:
                mask=(x>0)&(x<=s*vmax+1.e-10)
                layer[mask]=-self.allowance(x[mask]/s)*np.exp(.5*x[mask,None])
            else:layer=plus*np.exp(.5*x[:,None])
            C=np.c_[A,layer]
            scale=np.max(np.abs(C),axis=1)
            return C/scale[:,None],scale

        xlong=self.vlong*s
        Clong,slong=mat(xlong,G)
        end=np.geomspace(limit,6400,52)
        def grid(a):
            short=np.linspace(1,vmax,a*18+1)
            return np.unique(np.r_[xd,s*short,np.linspace(np.sqrt(xd[-1]),np.sqrt(limit),a*d)**2,
                                  end,-np.linspace(0,np.sqrt(limit),a*d)**2,-end])
        grid0=np.unique(np.r_[grid(22),np.linspace(s,s*vmax,8500)])
        Ag=mat(grid0)[0]
        h=highspy.Highs()
        for key,value in [('output_flag',False),('threads',1),('presolve','off'),('small_matrix_value',1e-12),
                ('dual_feasibility_tolerance',1e-10),('primal_feasibility_tolerance',1e-10),
                ('ipm_optimality_tolerance',1e-11),('solver','ipm'),('run_crossover','off')]:
            h.setOptionValue(key,value)
        h.addVars(n,np.r_[np.full(d+1,-np.inf),np.zeros(m)],np.full(n,np.inf))
        h.changeColsCost(n,np.arange(n,dtype=np.int32),obj)
        h.addRow(1.,1.,d+1,np.arange(d+1,dtype=np.int32),sign)
        h.addRow(-np.inf,-margin,1,np.array([d],dtype=np.int32),np.array([-1.]))
        extra=self.custom(h,d)
        count=h.getNumRow()
        live=np.empty(0)
        def solve(x,lidx,old=None):
            nonlocal live
            V=mat(x)[0]
            V=np.vstack([V,Clong[lidx]])
            # x=0 on the special long constraints for purposes of repricing.
            live=np.r_[live,x,np.zeros(len(lidx))]
            k=len(V)
            h.addRows(k,np.full(k,-np.inf),np.full(k,-margin),k*n,np.arange(0,k*n,n,dtype=np.int32),
                      np.tile(np.arange(n,dtype=np.int32),k),V.ravel())
            if extra is not None:
                new=extra(old,True)
                live=np.r_[live,np.zeros(new)]
            h.run()
            if h.getModelStatus()!=highspy.HighsModelStatus.kOptimal:
                raise ValueError(h.getModelStatus())
            sol=h.getSolution()
            z=np.array(sol.col_value)
            keep=np.asarray(sol.row_value[count:])>-max(4e-6,margin*100)
            drop=(count+np.flatnonzero(~keep)).astype(np.int32)
            h.deleteRows(len(drop),drop)
            live=live[keep]
            shadow=-np.asarray(sol.row_dual[count:])[keep]
            return z,shadow
        z,mu=solve(grid(5),np.arange(0,len(G),15))
        for it in range(steps):
            vl=Clong@z
            ids=np.flatnonzero(vl>-margin*.48)
            if len(ids)>180:
                # Take a few rows per region of long-edge distances.
                top=np.argsort(vl)[::-1]
                ind=np.unique((xlong[top]*10).astype(int),return_index=True)[1]
                ids=np.r_[top[:140],top[ind[vl[top[ind]]>0]]]
            q=Ag@z
            ix=np.flatnonzero((q[1:-1]>=q[2:])&(q[1:-1]>q[:-2]))+1
            ix=ix[grid0[ix-1]*grid0[ix+1]>0]
            xx=grid0[ix].copy()
            delta=(grid0[ix+1]-grid0[ix-1])/2
            for _ in range(5):
                A=mat(np.r_[xx-delta,xx,xx+delta])[0].reshape(3,len(xx),-1)
                a,b,c=(A@z)/np.linalg.norm(A,axis=2)
                xx+=delta*np.clip(.5*(a-c)/np.minimum(a+c-2*b,-1e-100),-1.,1.)
                delta*=.12
            x=np.r_[xd,xx,grid0[ix],grid0[[0,-1]]]
            # Do not impose a fictitious physical constraint below contact.
            x=x[(x>=s)|(x<=0)]
            e=mat(x)[0]@z
            val=(obj@z)*(s/8)**8/factorial(8)
            if self.show: print('step',it,len(live),'density',format(val,'.15f'),'long',len(ids),
                                'max',max(e),max(vl),'seconds',round(time.time()-start,1),flush=True)
            if max(max(e),max(vl))<-.19*margin and (extra is None or not extra(z,False)):break
            z,mu=solve(x[e>-margin*.48],ids,z)
        else: raise ValueError('joint search failed')
        print('stage',d,s,format(val,'.15f'),'kept',sum(z[d+1:]>1e-7),'seconds',round(time.time()-start,1),flush=True)
        idx=(live>0)&(live<=s*vmax+1e-10)&(mu>1.e-12)
        u=live[idx]
        self.v=u/s
        self.mu=mu[idx]*np.exp(u/2)/mat(u)[1]
        return z

    def update(self):
        # Linear dependence on M of the unnormalized allowance.
        x=self.v[:,None]
        shell=(x<self.T-1e-10)*x**(-self.k)
        outer=(x>=self.T-1e-10)&(x<self.B-1e-10)
        new=self.mu@(shell+outer*self.eta)
        self.M=np.clip(new,.96*self.N,1.04*self.N)
        print('tangents',np.min(self.M),np.max(self.M),flush=True)

    def finish(self,z,d,trim=1e-7):
        rows=[]
        for c,v,cost in zip(self.cols,self.M,z[d+1:],strict=True):
            if cost<=trim:continue
            base=Q(round(1e6*v),10**6)
            rows.append(dict(c.row,M=str(base),alpha=str(dyad(cost)/base**2)))
        return dict(self.w,caps=rows)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('base',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('more',type=Path,nargs='*')
    p.add_argument('--sub',type=int,default=2)
    p.add_argument('--final',type=int,default=5)
    p.add_argument('--adjust',type=int,default=1)
    p.add_argument('--degree',type=int,default=121)
    p.add_argument('--scale',type=float,default=18.8)
    p.add_argument('--trim',type=float,default=1e-7)
    p.add_argument('--margin',type=float,default=2e-8)
    p.add_argument('--show',action='store_true')
    a=p.parse_args()
    w=load(a.base)
    rows=w['caps']+list(screen(r for f in a.more for r in load(f)['caps']))
    sol=Joint(w,rows,a.sub,a.show)
    for it in range(a.adjust+1):
        z=sol.optimize(a.degree,a.scale,a.margin)
        w0=sol.finish(z,a.degree,a.trim)
        write(w0,a.out.with_suffix('.draft.json'))
        if it<a.adjust:sol.update()
    if a.final:
        new=blend(w0,sub=a.final,d=a.degree,s=a.scale,margin=a.margin,show=a.show)
        write(new,a.out)
