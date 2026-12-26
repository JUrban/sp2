"""A rounded trial vector is enough. Never trust the linear solver or eigenvalue."""
from math import isqrt, gcd
from fractions import Fraction
from verify import A,ctx,comb,transitions
import csv
from pathlib import Path
if not __debug__:
    raise RuntimeError("Enable assertions")


def setup(n,k,ranges):
    assert n>=6 and k>=0 and all(0<=j<=k<=a<=b for j,a,b in ranges)
    nodes=[(i,j) for j,a,b in ranges for i in range(a,b+1)]
    loc={v:i for i,v in enumerate(nodes)}
    assert nodes and len(nodes)==len(loc)
    edge={}
    for l,(i,j) in enumerate(nodes):
        for v,a,b in transitions(n,k,i,j):
            if v in loc:
                assert a>0 and b>0
                t=loc[v]
                if l<t:
                    edge[l,t]=(a,b)
                else:
                    c,d=edge[t,l]
                    edge[t,l]=isqrt(((a*c)<<120)//(b*d))
    assert all(isinstance(z,int) for z in edge.values())
    # h_i(n) h_j(n-2) times the two-row correction.
    x={i:A.bin_uiui(n+i-3,i)*(2*i+n-2)/(n-2) for i in {v[0] for v in nodes}}
    y={j:A.bin_uiui(n+j-5,j)*(2*j+n-4)/(n-4) for j,_,_ in ranges}
    root=[(x[i]*y[j]*((i-j+1)*(i+j+n-3))/((i+1)*(i+n-3))).sqrt() for i,j in nodes]
    return root,edge


def propose(s,root,edge):
    # Nothing here is trusted. The integer vector is rechecked below.
    from scipy.sparse import coo_matrix,eye
    from scipy.sparse.linalg import spsolve
    import numpy as np
    pairs=list(edge)
    weights=np.fromiter(edge.values(),float)*2.**-60
    B=coo_matrix((weights,np.array(pairs).T),shape=(len(root),)*2).tocsc()
    d=max(root)
    rhs=np.fromiter((float(x/d) for x in root),float)
    u=spsolve(B+B.T-float(s)*eye(len(root)),rhs)
    u*=2.**52/abs(u).max()
    return [max(0,round(float(z))) for z in u]


def certify(n,k,s,root,edge,v):
    p,q=s.numerator,s.denominator
    assert 0<p<q and len(root)==len(v) and all(type(z)==int and z>=0 for z in v)
    total=2*sum(w*v[i]*v[j] for (i,j),w in edge.items())
    den=total*q-(p<<60)*sum(z*z for z in v)
    assert den>0
    M=sum(x*z for x,z in zip(root,v))
    rank=A.bin_uiui(n+k-4,k)*(2*k+n-3)/(n-3)
    assert rank>0 and M>0
    h=(A(q-p)/q)
    inner=A(max(0,2*p-q))/q
    return (q-p)*(M*M)*(1<<60)/(rank*den)*(h/2)**(A(n)/2)/(1-inner**n)


def bound(n,k,s,ranges):
    ctx.prec=130
    s=Fraction(str(s))
    root,edge=setup(n,k,ranges)
    return certify(n,k,s,root,edge,propose(s,root,edge))
