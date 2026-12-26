"""Optional numerical search for the new contour. All proofs use cert.py."""
from ast import literal_eval
from pathlib import Path
from math import pi
import numpy as np
from scipy.optimize import linprog
xs=[0,.05,.1,.15,.2,.25,.27,.3,.32,.34,.36,.37,.38,.39,.4,.42,.44,.47,.5,.53,.555,.585,.62,.65]
def geom(v):
    r=np.zeros_like(v)
    u=1+r
    for _ in range(25):
        a=(r+u)/2
        x=a*v
        p=2*(1-a*a)-v*v*(1+a*a)**2
        Q=1+x*x-v*v
        mask=(.99999*p*(1+p*v*v/2+(p*v*v)**2/3)*(Q+x*x*v*v)>4*.2405*a)&(x*v < .04*pi*Q*.99999)
        r,u=np.where(mask,a,r),np.where(mask,u,a)
    return r*v
def contour(v):
    return np.minimum(np.floor(geom(v)*1e5-.5)/1e5,np.interp(v,[0,.36,.4,.44,.48,.52,.56,.6,.65],[1,.253,.194,.13,.084,.057,.033,.016,0]))
def load():
    items=(Path(__file__).resolve().parents[1]/'paired/cert.py').read_text().split('terms=')[1].split('poles=')[0]
    return np.array(literal_eval(items))/1e7
def kernel(v,x,b,t):
    y=v[:,None]
    X=x[:,None]
    A=0
    for l in [y-b,y+b]:
        S=X*X+l*l-t*t
        A+=S/(S*S+4*t*t*l*l)
    return A
def rhs(v,x,c=13.26):
    return 1-c*x*v*v/(1+x*x-v*v+x*x*v*v)**2
def solver(v,x,b,t,c=13.26):
    A=kernel(v,x,b,t)
    g=rhs(v,x,c)
    test=np.r_[np.arange(len(v))[::16],len(v)-1]
    for _ in range(60):
        res=linprog(-np.ones(len(b)),np.r_[A[test],-A[test]],np.r_[g[test],np.zeros(len(test))],method='highs',options={'threads':1})
        if not res.success:raise RuntimeError(res.message)
        err=A@res.x-g
        mx=np.maximum(err,-(A@res.x))
        if max(mx)<2e-7:break
        ind=np.argsort(mx)[::-1]
        test=np.unique(np.r_[test,ind[mx[ind]>1e-7][:8]])
    ids=res.x>1e-10
    return np.column_stack([b[ids],t[ids],res.x[ids]]),max(mx)


if __name__=="__main__":
 print(np.array(list(zip(xs,geom(np.array(xs)),contour(np.array(xs))))),flush=True)
 xgrid=np.array(xs[:20]+[.55])
 v=np.linspace(.0000001,xgrid[-1],2501)
 xx=contour(xgrid);xx[0]=0;xx[-1]=0
 x=np.interp(v,xgrid,xx)
 print('shape',np.c_[xgrid,xx],np.min(rhs(v,x)),flush=True)
 b,t,d=load().T
 x0=np.interp(b,*np.array([[0,0],[.09,.0656],[.17,.122],[.22,.1555],[.26,.1811],[.35,.2334],[.43,.125],[.49,.0575],[.55,0]]).T)
 t=t*np.interp(b,v,x)/x0
 B=np.linspace(.025,.54,31)
 T=np.linspace(.125,.96,8)[:,None]*np.interp(B,v,x)
 b=np.r_[b,np.broadcast_to(B,T.shape).ravel()]
 t=np.r_[t,T.ravel()]
 r,err=solver(v,x,b,t,13.26)
 print('initial',len(r),1+4*r[:,2].sum(),err,flush=True)
 ids=np.argsort(-r[:,2])[:60]
 b,t,d=r[ids].T
 t=np.minimum(.89*np.interp(b,xgrid,xx),t)
 v=np.linspace(0,.55,2401)
 x=np.interp(v,xgrid,xx)
 r,err=solver(v,x,b,t,13.23)
 r[:,2]*=.9995
 print('after shrinking',len(r),1+4*r[:,2].sum(),err)
 for triple in sorted(tuple(x) for x in np.rint(r*1e12).astype(int).tolist()):
    print(triple)
