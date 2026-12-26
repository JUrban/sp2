"""One-sided overlap bounds, all squares on integer grid."""
from interior import *
@lru_cache(1200)
def potential(i,x,X,j):
    c=sep(i,j)
    p=L[j]
    q=p
    # In y (squared radius of A), f_y-G decreases whenever
    # (1-sqrt(c)/sqrt(t))*y + c-X is negative.
    while (1-(r(c)/r(Z)).sqrt())*r(q)+r(c)-r(x)>=0:
        q+=U//256
    assert (1-(r(c)/r(Z)).sqrt())*r(q)+r(c)-r(x)<0
    assert q<M
    z=fu(q)-gmin(x,X,q,q,c)
    for y in range(p,q,U//256):
        z=np.maximum(z,fu(y)-gmin(x,X,y,y+U//256,c))
    return z
late=np.array([q>=Q(1,3) for q in times(Z,N)[:-1]])
def clipped(w,u,h):
    return np.where(late,np.minimum(w,u-h),w)
def end(i,a,b,n=0,promote=False,minangle=0):
    x,X=a;s,S=b
    th=max(gmin(x,X,s,S,H[i]),angleS(0,i,n),minangle)
    lo=budget(th)-cap(s)-n*S_COST-(cap(x) if promote else 0)
    p=potential(i,x,X,1)
    q=potential(i,x,X,2)
    w=-fl(X) if promote else fu(x)
    h=fl(S)
    exterior=fu(L[2])-th-gmin(L[2],M,s,S,H[2])
    enter=gmin(L[2],M,s,S,H[2])+gmin(L[2],M,x,X,sep(2,i))
    if i>=4:
        # max possible derivative contribution from theta clipping is
        # Z - 1/3 < beta, so evaluate at the angular lower bound.
        bound=lo-charge(np.maximum(p,exterior)+clipped(w,th,h))
        u=max(th,enter)
        bound=min(bound,lo+budget(u-th)-charge(np.maximum(p,q)+clipped(w,u,h)))
    else:
        bound=lo-charge(np.maximum(p,q)+w)
    return bound
def f3strong(a,b):
    x,X=a;s,S=b
    th=gmin(x,X,s,S,H[3])
    p=np.maximum(potential(3,x,X,1),potential(3,x,X,2))
    w=fu(x)
    h=fl(S)
    worst=budget(th+200000000)-cap(s)-charge(p+w)
    for u in range(th,th+200000000,25000000):
        val=budget(u)-cap(s)-charge(p+np.minimum(w,u+25000000-h))
        worst=min(worst,val)
    return worst
