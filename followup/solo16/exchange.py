"""Exchange optimization for the 16D kernel, with a priced opposite edge.

Built on sprint/a19/bv3/discover.py. The kernel expansion orders the
constant block so only its first basis element is nonzero at 1.
"""
import argparse
import time
import sys
import json
from pathlib import Path
import numpy as np
from numpy.polynomial.chebyshev import chebvander
from scipy.special import eval_gegenbauer
HERE=Path(__file__).resolve().parent
BVPATH=HERE.parents[1]/'sprint/a19/bv3'
sys.path.insert(0,str(BVPATH))
import discover
from discover import BV,fast
from flint import fmpq as Q

def table(name):
    if not name:return np.array([4.1,4.2]),np.zeros(1),0
    data=json.loads(Path(name).read_text())
    e=np.array(list(map(float,map(Q,data['edges']))))
    b=np.array(list(map(float,map(Q,data['fees']))))
    return e,b,float(Q(data['h']))

class Exchange(BV):
    def vals(self,tx,diagonal=False):
        r=np.zeros((len(tx),len(self.q)))
        u,v,t=tx.T
        c=self.c
        for _ in range(1 if diagonal else 3):
            if not diagonal:u,v,t=v,t,u
            U=chebvander((2*u+1-c)/(1+c),self.d)
            V=chebvander((2*v+1-c)/(1+c),self.d)
            h=np.ones_like(u)
            old=h*0
            for k,(sl,C,i,j,off) in enumerate(self.blocks):
                A=U[:,:len(C)]@C
                B=V[:,:len(C)]@C
                if k==0:
                    for R,x in [(A,u),(B,v)]:
                        R[x==1.,0]=30.
                        R[x==1.,1:]=0.
                r[:,sl]+=(A[:,i]*B[:,j]+A[:,j]*B[:,i])*off*h[:,None]*np.where(i==j,.5,1)
                z=(2*k+self.n-3)/(k+self.n-3)
                h,old=z*(t-u*v)*h+(1-z)*(1-u*u)*(1-v*v)*old,h
        return r

    def diag(self,x):
        return self.vals(np.c_[x,x,x*0+1],True)+2*self.lam*self.vals(np.c_[x*0+1,x,x],True)

    def cyc(self,order=16):
        T=.5/(1-self.c)+5e-5
        x=np.linspace(1,T,order)
        u,v=np.triu_indices(len(x))
        A,B=x[u],x[v]
        a,b=A**self.power,B**self.power
        def row(z,loss):
            return self.pair(z)-loss[:,None]*self.diag(z)
        X=row((A+B-1)/(2*np.sqrt(A*B)),1-.5/a-.5/b)
        Y=row((1+B-A)/(2*np.sqrt(B)),.5-.5/b)
        Z=row((1+A-B)/(2*np.sqrt(A)),.5-.5/a)
        return (X+a[:,None]*Y+b[:,None]*Z)/(1+a+b)[:,None]

    def configure(self,lam,prices=None,pcap=400.):
        self.lam=lam
        self.prices=prices
        self.pcap=pcap
        self.edges,self.fees,self.h=table(prices)
        self.theta=(1-(1+self.h)**(-self.power))/2
        # Probe both sides of each discontinuity, with a uniform grid in between.
        self.points=np.unique(np.r_[self.pgrid,1-self.edges/2])
        self.points=self.points[(self.points>=-1)&(self.points<=.5)]
        self.pvalues=self.pair(self.points)
        self.fvalues=self.diag(self.points) if self.h else 0
        self.limits=self.fee(self.points)
        extra=self.diag(np.linspace(-1,self.c,251))
        cyc=self.cyc()
        self.fixed=np.vstack([cyc,-extra,self.pair(np.linspace(.5,self.c,65))])
        self.bfixed=np.r_[np.full(len(cyc),-1-self.pm),
                np.full(len(extra),-3e-4),np.full(65,pcap-1)]
        return self

    def fee(self,x):
        a,b=self.edges,np.r_[self.fees,0.]
        y=2*(1-x)
        return np.minimum(b[np.searchsorted(a,y-1e-10)-1],
                          b[np.searchsorted(a,y+1e-10)-1])

    def constraints(self,px):
        P=self.pair(px)
        a=[P,self.fixed]
        b=[self.fee(px)-1-self.pm,self.bfixed]
        if self.h:
            j=self.fee(px)>0
            a.append(P[j]-self.theta*self.diag(px[j]))
            b.append(np.full(j.sum(),-1-self.pm))
        return np.vstack(a), np.concatenate(b)

    def solve_tx(self,tx,px,verbose=False):
        T=self.vals(tx)
        A,b=self.constraints(px)
        rhs=np.r_[np.full(len(tx),-self.tm),b,np.zeros(len(self.q))]
        result=fast.solve(self.q/400,(T,A),rhs,len(tx)+len(A),self.d,self.blocks,verbose)
        z=np.array(result.x)
        z[:2*self.d]=np.maximum(z[:2*self.d],0)
        K=[]
        for sl,C,i,j,off in self.blocks:
            M=np.zeros_like(C)
            M[i,j]=M[j,i]=z[sl]*off
            a,V=np.linalg.eigh(M)
            M=(V*a.clip(min=1e-14))@V.T
            z[sl]=M[i,j]/off
            K.append((C@M@C.T).ravel())
        a=z[:2*self.d].sum()
        f=900*z[2*self.d]
        print('solve',result.status,len(z),len(tx)+len(A),result.iterations,round(result.solve_time,2),
              'N',round(1+a+f,6),'gamma',round((1+a+self.lam*(2-self.lam)*f)/(1+a+f),5),
              'sample',max(T@z),max(A@z-b),flush=True)
        return z,np.concatenate(K),np.array(result.z)[:len(tx)]

    def pair_peaks(self,z):
        pa=self.pvalues@z+1
        e=pa-self.limits
        if self.h:e=np.maximum(e,pa-self.theta*(self.fvalues@z))
        ix=(e>=np.r_[-1e10,e[:-1]])&(e>=np.r_[e[1:],-1e10])
        return self.points[ix&(e>=-.99*self.pm)],max(e)

    def run(self,out,seed,steps,mesh=0):
        start=time.time()
        tx=discover.mesh(self.c,mesh or (self.d+1))
        px=np.linspace(-1,.5,2*self.d+7)
        if seed:
            a=np.load(seed)
            ax=a['tx']
            # Retain contacts that lie inside the chosen domain.
            ax=ax[ax.max(axis=1)<=self.c+1e-9]
            _,idx=np.unique(ax.round(2),axis=0,return_index=True)
            ax=ax[idx]
            tx,px=np.vstack([tx,ax]),np.unique(np.r_[px,a['px']])
        for it in range(steps+10):
            z,K,y=self.solve_tx(tx,px)
            x,vo=self.pair_peaks(z)
            px=np.unique(np.r_[px,x])
            new=self.peaks(K,z,195)
            vmax=self.scan(K,new).max(initial=-1)
            print(it,'new',len(new),vmax,'pairs',len(x),vo,'total',round(time.time()-start,1),flush=True)
            # Retain the exchange set. Poorly resolved extreme points make
            # trimming to the largest dual weights unreliable in this problem.
            tx=np.unique(np.vstack([tx[y>2e-6],new]),axis=0)
            np.savez(out,power=self.power,weighted=True,n=self.n,d=self.d,c=self.c,kmax=self.kmax,
                     K=K,z=z,tx=tx,px=px,lam=self.lam,tm=self.tm,pm=self.pm)
            if it+1>=steps and vmax<1.6e-4 and vo<2.e-4:break

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('out')
    p.add_argument('c',type=float)
    p.add_argument('power',type=int)
    p.add_argument('lam',type=float)
    p.add_argument('--degree',type=int,default=20)
    p.add_argument('--seed')
    p.add_argument('--kmax',type=int,default=12)
    p.add_argument('--steps',type=int,default=12)
    p.add_argument('--tm',type=float,default=1.5e-6)
    p.add_argument('--pm',type=float,default=2e-5)
    p.add_argument('--reg',type=float,default=.001)
    p.add_argument('--penalty',type=float,default=0)
    p.add_argument('--mesh',type=int,default=0)
    p.add_argument('--fees',default=str(HERE/'mid-fine.json'))
    args=p.parse_args()
    b=Exchange(16,args.degree,args.c,args.kmax,args.reg,args.tm,args.pm,True,power=args.power,penalty=args.penalty)
    b.configure(args.lam,args.fees)
    b.run(args.out,args.seed,args.steps,args.mesh)
