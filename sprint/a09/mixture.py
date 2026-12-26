"""Numerical radial LP with several independent kernel columns."""
from angular import F, ROOT, codes, data, floats, ref
import numpy as np
import time
from compact_profiles_20261212 import search as compact
from radial import HERE
import math

def radial_lp(n,s,d,margin,models,counts):
    all_knots=np.unique(np.concatenate([x for x,y,a,b,j,t,total in models]))
    tau=np.array([float(t) for t,m in counts])
    num=np.array([m for t,m in counts])
    edges=s*np.unique(np.r_[1+all_knots,tau])
    ext=len(models)+len(tau)
    sign=(-1.)**np.arange(d+1)
    def rows(x):
        u=abs(x)
        A=compact.lag(n,d,u)
        Fourier=x<s-.01
        A[Fourier]*=-sign
        H=np.zeros((len(x),ext))
        ind=(~Fourier)&(u<2.1*s)
        w=u[ind]/s-1
        for i,(X,Y,a,b,j,t,B) in enumerate(models):
            h=t*np.exp(-np.interp(w,X,Y))
            if j:
                factor=np.where(w>X[j]+1e-10,2*a-b*h,np.where(w<X[j]-1e-10,2-h,np.minimum(2-h,2*a-b*h)))
            else: factor=2-h
            H[ind,i]=np.where(w<X[-1]-1e-10,h*factor/B,0)
        if len(tau):
            H[ind,len(models):]=((w[:,None]+1)<tau-1e-10)/num
        H[ind]*=np.exp(u[ind]/2)[:,None]
        M=np.c_[A,-H]
        return M/np.max(abs(M),axis=1,keepdims=True)
    limit=4*d+2*n+40
    def grid(k):
        end=np.geomspace(limit,6400,65)
        return np.r_[edges,np.linspace(s,s+4,20*k,endpoint=False),
                     np.linspace(np.sqrt(s+4),np.sqrt(limit),d*k,endpoint=False)**2,end,
                     -np.linspace(0,np.sqrt(limit),d*k,endpoint=False)**2,-end]
    solve=compact.lp(np.ones(d+1+ext),np.r_[sign,np.zeros(ext)],margin,ext)
    grid0=np.unique(np.r_[grid(18),np.linspace(s,s*(1+all_knots[-1]),8501)])
    M=rows(grid0)
    z=solve(np.vstack([rows(grid(4)),-np.eye(d+1+ext)[d]]))
    for _ in range(25):
        f=M@z
        take=np.flatnonzero((f[1:-1]>f[:-2])&(f[1:-1]>=f[2:]))+1
        take=take[grid0[take-1]*grid0[take+1]>0]
        x=grid0[take].copy()
        step=(grid0[take+1]-grid0[take-1])/2
        for j in range(4):
            D=rows(np.r_[x-step,x,x+step]).reshape(3,len(x),-1)
            p,m,q=(D@z)/np.linalg.norm(D,axis=2)
            x+=step*np.where(p+q<2*m,np.clip(.5*(p-q)/np.minimum(p+q-2*m,-1e-50),-1.,1.),0.)
            step*=.1
        C=rows(np.r_[x,grid0[take],edges,grid0[[0,-1]]])
        val=C@z
        if val.max()<-margin*.25: return z
        z=solve(C[val>=-margin*.55])
    raise ValueError('radial exchange failed')

from joint import fit_joint
from dilate import promote
import argparse

def mixed(n,j=28,extra=4,m=.015,amp=None,radius=1.,steep=1.,sweep=None):
    """Use a common amplitude divided by B, so the LP columns combine linearly."""
    baseline=ref.read(ROOT/f"bounds/certificates/d{n}.json")
    source=data(n)[0]
    X=[F(x)*F(radius) for x in source['knots']]
    assert X[-1]<1
    amp=amp or float(F(baseline['amplitude']))
    Xtext=list(map(str,X))
    Ytext=[str(F(y)*F(steep)) for y in source['phi']]
    X,Y,c=floats(X),floats(Ytext),floats(source['gegenbauer'])
    s=float(F(baseline['s0']))
    d=len(baseline['laguerre'])-1
    margin=baseline['margin']
    counts=codes(n,False,baseline.get('extra',[]))
    ratio=amp/sum(c)
    blocks=[]
    models=[]
    sweep=sweep or [(.00035,.25),(.0008,.08),(.0015,.08),(.0022,.12),(.003,.22)]
    for benefit,diag in sweep:
        try:
            C,L,D=fit_joint(n,j,c,X,Y,extra=extra,m=m,benefit=benefit,diag=diag*np.exp(-Y[j]))
        except ValueError as e:
            print(n,benefit,repr(e),flush=True)
            continue
        B=sum(C)
        models.append((X,Y,L[0],sum(D)/B,j,ratio*B,B))
        blocks.append(np.array([C,L,D]))
    if not blocks: raise ValueError('no angular candidates')
    z=radial_lp(n,s,d,margin,models,counts)
    costs=z[d+1:d+1+len(blocks)]
    amount=costs.sum()
    C,L,D=np.einsum('i,ijk->jk',costs/amount,np.array(blocks))
    C[0]=1.
    est=sum(z)*(s/8)**(n/2)/math.gamma(1+n/2)/sum(z[i]*(-1)**i for i in range(d+1))
    text=lambda arr:[str(F(x)) for x in arr]
    w=dict(n=n,amplitude=str(F(ratio*sum(C))),s0=str(F(s)),C=str(F(amount)),split=j,
           laguerre=text(z[:d+1]),costs=text(z[d+1+len(blocks):]),margin=margin,extra=baseline.get('extra',[]),
           gegenbauer=text(C),between=text(L),long=text(D))
    if radius!=1.: w['knots']=Xtext
    if steep!=1.: w['phi']=Ytext
    print(n,j,'ratio',np.round(costs/amount,4),'amp',round(ratio*sum(C),6),'gain',round((1-est/float(baseline['upper']))*1e6,5),'ppm',flush=True)
    return w,est

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('dims',type=int,nargs='+')
    p.add_argument('-j',type=int,default=28)
    p.add_argument('-m',type=float,default=.015)
    p.add_argument('--amp',type=float)
    p.add_argument('--extra',type=int,default=4)
    p.add_argument('--radius',type=float,default=1.)
    p.add_argument('--steep',type=float,default=1.)
    p.add_argument('--sweep',type=float,nargs=2,action='append',metavar=('BENEFIT','DIAGONAL'),
                   help='Each occurrence proposes one pair of objective weights.')
    args=vars(p.parse_args())
    for n in args.pop('dims'):
        t0=time.time()
        try:
            promote(*mixed(n,**args))
        except Exception as e:
            print(n,repr(e),flush=True)
        print(n,'sec',round(time.time()-t0,2),flush=True)
