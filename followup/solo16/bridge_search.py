"""Numerically propose joint Poisson and angular certificates in dimension 16.

Use bridge_check.py for the proof, with no numerical optimization.
"""
import json
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from even_probe import lag

SCALE={'lines':1,'energy':1,'defects':600,'excess':500}
GUARD={'lines':1.e-8,'energy':8.e-9,'defects':1.e-9,'excess':3.e-9}

def cost(t,mode):
    a=t*t
    D=a*(a-1)*(a-4)/4096
    e=np.abs(t-np.rint(t))
    return {'lines':t*0.,
        'energy':D,
        'defects':e+np.maximum(e-.16,0.)+1000*D,
        'excess':np.where(t==2,0.,np.maximum(0.,a*(a-1)*(8-a)/48))}[mode]

class Search:
    """Variables z, u[2,4,6], two balance coefficients, rho, lambda, total."""
    def __init__(self,mode,d=49,g=16./3):
        self.mode,self.d,self.g=mode,d,g
        self.delta=3-g/2.
        self.nv=d+9
        self.sig=(-1.)**np.arange(d+1)
        self.c0=np.ones(d+1)-self.sig*(np.pi/2)**8/16
        self.F4=self.f(4)[0]
        self.limit=4*d+115
        self.norm=SCALE[mode]
        self.start=8 if mode=='defects' else g

    def f(self,a):
        x=4*np.atleast_1d(a)
        return 2*lag(16,self.d,x)*np.exp(-.5*x)[:,None]

    def zeros(self,length):
        return np.zeros((length,self.nv))

    def rays(self,X):
        M=self.zeros(len(X))
        H=lag(16,self.d,abs(X))
        H[X<=0]*=-self.sig
        H/=np.max(abs(H),axis=1)[:,None]
        M[:,:self.d+1]=H
        return M

    def grid(self,m):
        r=self.d*m
        us=np.geomspace(self.limit,3500,40)
        v=np.sqrt(self.limit)
        t=np.r_[-np.linspace(v,0,r),np.linspace(np.sqrt(4*self.start),v,r)]
        return np.r_[t*abs(t),-us,us]

    @staticmethod
    def peaks(val,Y,cuts):
        r=val(Y)
        ix=(r[1:-1]>=r[:-2])&(r[1:-1]>=r[2:])&((r[1:-1]>r[:-2])|(r[1:-1]>r[2:]))
        for cut in cuts:ix&=((Y[2:]-cut)*(Y[:-2]-cut)>0)
        ix=np.nonzero(ix)[0]+1
        x=Y[ix].copy()
        step=np.minimum(Y[ix+1]-x,x-Y[ix-1])
        if not len(x):return x,x
        for i in range(6):
            lo,mid,hi=val(np.r_[x-step,x,x+step]).reshape((3,len(x)))
            x+=step*np.clip(.5*(lo-hi)/np.minimum(lo+hi-2*mid,-1e-60),-1.,1.)
            step*=.13
        return x,val(x)

    def extra(self,z):
        b=np.sqrt(self.limit)
        r=42*self.d
        Y=np.r_[-np.linspace(b,0,r),np.linspace(np.sqrt(4*self.start),b,r)]
        def val(t):
            H=self.rays(t*abs(t))
            return (H@z)/np.linalg.norm(H,axis=1)
        x,err=self.peaks(val,Y,[0.])
        return x*abs(x),err

    def objects(self,N):
        M=self.zeros(len(N))
        M[:,:self.d+1]=self.c0+N[:,None]*self.F4
        M[:,-8:-5]=N[:,None]
        M[:,-3]=65535-N
        M[:,-2]=N*(N-1)
        M[:,-1]=-1
        a=N*(2160-N)/3072.
        b={'lines':-N,'energy':a,'defects':1000*a,'excess':N*0.}[self.mode]
        return M,-b/self.norm

    def angles(self,t,m):
        # m=0 for t=2. m=16 for the whole orthogonal class at t=0.
        M=self.zeros(len(t))
        d=self.d
        i,j=(t==0)&(m==16),t==2
        k=~(i|j)
        M[j,:d+1]=self.f(12)/2
        M[i,:d+1]=self.f(8)/15
        M[i,-3]=-1/240
        M[k,:d+1]=self.f(8+2*t[k])/2+self.f(8-2*t[k])/(2*m[k,None])
        M[k,-3]=-.5/m[k]
        x=t/4
        P=[x*0.+1,x]
        for h in range(1,6):
            P.append(((2*h+14)*x*P[-1]-h*P[-2])/(h+14))
        M[:,-8:-5]=np.stack(P[2::2],axis=1)
        for r in range(2):
            M[k,-5+r]=(m[k]-1)*(3*(t[k]-1))**(2*r+1)
        M[:,-2]=-1
        return M,-cost(t,self.mode)/self.norm

    def single(self,s):
        M=self.zeros(len(s))
        M[:,:self.d+1]=self.f(s)
        M[:,-3]=-1.
        return M

    def refine(self,z):
        extra_t,extra_m=[],[]
        for m in range(1,16):
            def val(t):
                A,b=self.angles(t,np.full(len(t),m))
                return A@z-b
            lo,hi=1-self.delta if m>1 else 0.,1+self.delta
            mesh=np.linspace(0,np.pi/2,251)
            x,err=self.peaks(val,lo+(hi-lo)*np.sin(mesh)**2,[])
            t=x[err>GUARD[self.mode]*.025]
            extra_t.extend(t)
            extra_m.extend([m]*len(t))
        v=lambda a:self.single(a)@z
        x,err=self.peaks(v,np.linspace(self.g,8.,121),[])
        return extra_t,extra_m,x[err>1.e-10]

    def solve(self,verbose=False,tol=4e-9,ng=20):
        d=self.d
        N=np.arange(2080,2250)
        O,b=self.objects(N)
        D=self.delta
        e=np.linspace(1-D,1+D,ng+1)
        m=np.repeat(np.arange(2,16),len(e))
        tt=np.r_[2.,0.,1.,np.linspace(0,1+D,3*ng+1),.16,.5,.84,1.,1.16,np.tile(e,14)]
        m=np.r_[0,16,36,np.ones(3*ng+6),m]
        l=np.linspace(self.g,8.,ng*2)
        X=self.grid(6)
        c=np.zeros(self.nv)
        c[-1]=1.
        scales=np.r_[np.full(d+1,1.e3),np.full(3,1.e-3),np.full(2,1.e-5),1.e-3,1.e-5,1000.]
        bounds=[(None,None)]*(d+1)+[(0,None)]*3+[(None,None)]*2+[(0,None),(None,None),(None,None)]
        for it in range(21):
            A,a=self.angles(tt,m)
            Y=self.single(l) if self.start==8 else self.zeros(0)
            base=np.vstack([O,A,Y])
            bb=np.r_[b,a,np.full(len(Y),-1.e-9)]
            rows=np.r_[np.full(len(N),.001),np.full(len(tt),1.e4),np.full(len(Y),100.)]
            M=np.vstack([base*rows[:,None],self.rays(X)*.001])*scales
            rhs=np.r_[bb*rows,np.full(len(X),-tol)]
            sol=linprog(c,A_ub=M,b_ub=rhs,bounds=bounds,method='highs-ipm',options={
                'primal_feasibility_tolerance':1e-10,'dual_feasibility_tolerance':1e-10,
                'ipm_optimality_tolerance':1e-11})
            if not sol.success:raise RuntimeError(sol.message)
            z=sol.x*scales
            add,err=self.extra(z)
            at,am,al=self.refine(z)
            if verbose:print(it,'val',z[-1]*self.norm,'rays',err.max(initial=-1),
                'new angles',len(at),'new lengths',len(al),flush=True)
            if err.max(initial=-1)<0 and not len(at) and not len(al):break
            X=np.r_[X,add[err>-tol*5]]
            tt=np.r_[tt,at]
            m=np.r_[m,am]
            l=np.r_[l,al]
        print('result',self.g,self.mode,d,z[-1]*self.norm,'at',N[np.argmax(O@z-b)],'rho',z[-3])
        # Include the target scaling in every multiplier and round to dyadics.
        z[-2]+=GUARD[self.mode]
        def ints(v,p):return [round(float(t)*(2.**p)) for t in (v*self.norm)]
        return dict(z=ints(z[:d+1],36),w=ints(z[-8:-1],46))

if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    p.add_argument('mode',choices=list(SCALE))
    p.add_argument('--degree',type=int,default=49)
    p.add_argument('--gap',type=float,default=16/3)
    w=p.parse_args()
    prop=Search(w.mode,w.degree,w.gap).solve(True)
    w.out.write_text(json.dumps(prop)+'\n')
