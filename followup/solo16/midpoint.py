"""Numerical pilot of a payment for two very short edges with distant endpoints."""
import os
from diagnose import *
from scipy.special import eval_gegenbauer
from scipy.optimize import linprog

def midbounds(d,h):
    """Spherical LP bound in a ball of squared radius H=(2+h)/2-d/4.
    A linear, quadratic or cubic polynomial suffices in the range we use."""
    H=(2+h)/2-d/4
    if H<.25:return 1.
    t=1-.5/H
    U=1-1/t if t<0 else 1.e9
    if t<1/16: U=min(U, 2*(1-t)/(1/16-t))
    if 0<t<.25:
        b=1/(16*t)
        U=min(U,(1+b)**2*(1-t)/((2*b-t)/16-t*b*b))
    return np.floor(U+1e-8)

def makebins(h=.008,step=.01,scale=.7,lo=1.575,hi=3.625):
    base=load()
    cols=columns(base)
    xs=np.arange(lo,hi+1e-8,step)
    vv=xs[:-1,None]+np.linspace(0,step+2*h,101)
    ss=slack(base,cols,vv.flatten()).reshape(vv.shape).min(axis=1)
    wts=sum(float(F(m))/(c.M*c.r)**2 for m,c in zip(base['costs'],cols))
    Ns=np.array([midbounds(x,h) for x in xs[:-1]])
    fees=scale*np.maximum(ss,0)/wts/Ns
    return xs,fees,Ns

def cheb(p,l=-1,r=.68):
    """Evaluate high degree exact polynomials in a stable scaled basis."""
    n=p.degree()
    v=np.cos(np.linspace(0,np.pi,n+1))
    u=l+(v+1)*(r-l)/2
    f=np.array([approx(p(dyad(x))) for x in u])
    return np.polynomial.Chebyshev.fit(u,f,n,domain=[l,r])

class Cone:
    def __init__(self,row,hd=40):
        self.row=row
        w=row['cap']
        self.c=c=float.fromhex(w['s0_hex'])
        self.t=T=.5/(1-c)
        self.k=k=row['power']
        self.shift=shift=Q(row['self_shift'])
        self.hd=hd
        self.j=np.arange(1,hd+1)
        self.g1=eval_gegenbauer(self.j,7,1.)
        p,m,f=polynomial(w,True,shift)
        self.gross=float(m)
        self.pair=cheb(p)
        self.f=cheb(f)
        self.old=np.zeros(hd)
        a=np.array(list(map(float,map(number,w['a']))))
        self.old[:len(a)]=a
        self.trace=float(m)-1-a.sum()
        self.G0=self.trace-float(number(w['b']['b00']))
        self.obj=np.r_[self.trace,np.ones(hd)]
        self.gcoef=np.r_[self.G0*float(shift*(2-shift)),np.ones(hd)]
    def raw(self,x):
        a=eval_gegenbauer(self.j,7,x[:,None])/self.g1
        return np.c_[self.pair(x)-1-a@self.old,a]
    def cyc(self,samples=29):
        # Normalize the shortest side to one.
        T=self.t+6e-5
        a=np.r_[np.linspace(1,T,samples),1+(T-1)*np.arange(1,samples+1)**2/samples**2]
        i,j=np.triu_indices(len(a))
        A,B=np.minimum(a[i],a[j]),np.maximum(a[i],a[j])
        q,r=A**self.k,B**self.k
        def row(u,deficit):
            z=self.raw(u)
            z[:,0]-=deficit*self.f(u)
            return z
        X=row((A+B-1)/(2*np.sqrt(A*B)),1-.5/q-.5/r)
        Y=row((1+B-A)/(2*np.sqrt(B)),.5-.5/r)
        Z=row((1+A-B)/(2*np.sqrt(A)),.5-.5/q)
        return (X+q[:,None]*Y+r[:,None]*Z)/(1+q+r)[:,None]
    def minimize(self,bins,h,margin=2e-6,penalty=0,verbose=False):
        edges,gap,_=bins
        theta=(1-(1+h)**-self.k)/2
        y=np.linspace(1,4,12501)
        y=np.unique(np.r_[y,edges-1e-8,edges,edges+1e-8])
        x=1-y/2
        mat=self.raw(x)
        lim=np.r_[gap,0][np.searchsorted(edges,y,'right')-1]
        mats=mat.copy()
        mats[:,0]-=theta*self.f(x)
        T=self.cyc()
        init=np.r_[np.arange(0,len(y),50),len(y)-1]
        A=np.vstack([T,mat[init],mats[init]])
        b=np.r_[np.zeros(len(T)),lim[init],np.zeros(len(init))]
        for it in range(35):
            opt=linprog(self.obj-penalty*self.gcoef,A_ub=A,b_ub=b-1-margin,
                  method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
            if not opt.success:raise ValueError(opt.message)
            z=opt.x
            delta=1+mat@z-lim
            delta2=1+mats@z
            if max(delta.max(),delta2.max())<-margin*.70:break
            def peaks(d):
                idx=np.where((d>=np.r_[-1e8,d[:-1]])&(d>=np.r_[d[1:],-1e8])&(d>=-margin*.8))[0]
                return idx
            i=peaks(delta);j=peaks(delta2)
            A=np.vstack([A,mat[i],mats[j]])
            b=np.r_[b,lim[i],np.zeros(len(j))]
        if verbose:
            p=mat@z+1
            near=np.where((p>0)&(p>=np.r_[-1e8,p[:-1]])&(p>=np.r_[p[1:],-1e8]))[0]
            print('active',[(round(y[q],5),round(p[q],7)) for q in near][:30],flush=True)
        M=1+self.obj@z
        g=(1+self.gcoef@z)/M
        print(f"cap {self.c:.3f} gain {self.gross-M:.4f} s {z[0]:.6f} N {M:.5f} gamma {g:.6f} cycles {it+1}",flush=True)
        return z,Column(self.t,M,self.k,g,float(Q(self.row['tangent'])))

if __name__=='__main__':
    w=load(); cols=columns(w)
    cones=[Cone(r) for r in w['weighted']]
    for h,scale in [(0,0),(.002,.6),(.008,.8),(.016,.8),(.03,.85)]:
        print('h',h,'scale',scale)
        bins=makebins(h,scale=scale)
        nn=[q.minimize(bins,h,verbose=h==.008)[1] for q in cones]
        # Bound achievable with changed costs in the absence of the fees.
        out=solve(nn)
        print('fit before paying edge fees',out[0],out[1][-3:],flush=True)
