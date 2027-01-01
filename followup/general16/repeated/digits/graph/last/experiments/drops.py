"""Small program for the two coordinate cosets."""
import numpy as np
from scipy.optimize import linprog


def upper(p0,p1,n=8):
    # variable 1: population, then pairs delivered
    a=np.linspace(0,.5,101)
    d=np.array([a,.5-a])
    # use continuous D(d)>=2d/(1+2d) plus D(d)>=.5 for d>=.25
    rates=np.maximum(2*d/(1+2*d),.5*(d>=.25))
    p=[p0,p1]
    M=[];T=[]
    r=len(a)
    for i in [0,1]:
        P=np.zeros((r,3*r))
        P[:,r*(i+1):r*(i+2)]=np.eye(r)
        M.append(-np.sum(P,axis=0,keepdims=True));T.append([1-2*p[i]])
        m=P.copy()
        m[:,:r]=-np.diag(p[i]*(1-rates[i]))
        M.append(m);T.append(np.zeros(r))
        idx=np.argsort(-d[i])
        M.append(np.cumsum(P[idx],axis=0));T.append(1-2*d[i,idx])
    res=linprog(np.r_[np.ones(r),np.zeros(2*r)],np.vstack(M),np.concatenate(T))
    return res.fun


if __name__=="__main__":
    for p1 in [.50,.54,.56,.58,.60,.62,.64,.66,.68,.70,.72,.74,.76,.78,.8]:
        lo,hi=.5,1.001
        for _ in range(10):
            p0=.5*(lo+hi)
            v=upper(p0,p1)
            if v is not None and v<=1:lo=p0
            else:hi=p0
        print(p1,lo,lo+p1)
