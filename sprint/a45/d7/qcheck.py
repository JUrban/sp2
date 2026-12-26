from auxiliary import cheby
from triples import E0,spot
from common import *
def qs():
    weights=[Q(i,10) for i in [9,10,10,10,6,10]]
    v=json.loads((here/"pair_price.json").read_bytes())
    assert len(v)==6 and all(len(c)==13 for c in v)
    che=cheby(12)
    out=[]
    for i,c in enumerate(v):
        a,b=E0[i:i+2]
        T=sum(Q(q,10**9)*p for q,p in zip(c,che))((2*X-a-b)/(b-a))
        T*=weights[i]
        out.append(T)
    return out
def slack(i):
    V=spot(i)
    v=[Ms[0][j,7] for j in range(7)]
    P=(2*sum(x*y for x,y in zip(V,v))+sum(bil(V,m,V)*(1-X**2)**j for j,m in enumerate(Ms)))/3
    return sum(hs)+P+bump*V[3]*142/500
def box(i,q):
    # radial Bernstein control points in d,e; each polynomial in angular u
    B=bernpolys(ph[0],breaks[0],breaks[1],3)
    coeff=[B*m*B.transpose() for m in As]
    h=slack(i)
    P=[[-10**6*(h+sum(C[r,s]*G[l] for l,C in enumerate(coeff)))-q for s in range(4)] for r in range(4)]
    a,b=E0[i:i+2]
    A=bernpolys(sum(P,[]),a,b,20)
    return [[[A[k,j+4*i] for k in range(21)] for j in range(4)] for i in range(4)]
def check(i,q):
    import numpy as np
    from triples import ceil,split
    B=ceil(-np.array(box(i,q),object),10**8)
    assert abs(B).max()<2**41,abs(B).max()
    count=0
    def rec(T,n):
        nonlocal count
        count+=1
        if T.max()<=0:return
        assert n<50 and T[::3,::3,::20].max()<=0,(n,T.max(),count)
        j=np.argmax([np.max(abs(np.diff(T,axis=j))) for j in range(3)])
        for H in split(T,j):rec(H,n+1)
    rec(B,0)
    print('q',i,count,flush=True)
