"""Explore the reversed determinant table, no certification."""
from math import sqrt,sin,pi,ceil,floor,isqrt
from functools import lru_cache


@lru_cache(None)
def charge(D):
    out=0
    for k in range(2,isqrt(D)+1):
        r,m=divmod(D,k*k)
        if m or r%4>=2:continue
        out=max(out,1/sin(pi/k)+charge(r))
    return out


def sine(h,k,l):
    u=h-l
    t=0
    i=1
    while u>1e-10:
        b=min(u,l*2)
        t+=b*sin(pi*i/k)
        u-=b
        i+=1
        if i>k:raise ValueError((h,k,l))
    return t


def bound(h,D,H,limit=48):
    if h>192/sqrt(D):return 0,None
    ks=[]
    for k in range(2,limit):
        n=D*k*k
        b=H.get(n,256/sqrt(n))
        if k*b+1e-8<h:continue
        s=sine(h,k,b)
        g=max(0,h-b)/4
        ks.append((s*s,g*g,k))
    ks.append((0,max(h-256/(sqrt(D)*limit),0)**2/16,limit))
    v,z=max((min((1-t)*s+t*g for s,g,k in ks),t) for t in (i/20 for i in range(21)))
    k=min(ks,key=lambda row:(1-z)*row[0]+z*row[1])[-1]
    return (h/v if v>0 else 1e5),(round(z,3),k)


def table(F=31.96,loss=3,cut=16,ct=charge):
    A=F-loss
    H={}
    out={}
    for D in range(int((256/cut)**2),0,-1):
        if D%4>=2:continue
        u=min(256/sqrt(D),A)
        lo=0.1
        while u-lo>.002:
            m=(u+lo)/2
            B=bound(m,D,H)[0]+(1/m if m<=192/sqrt(D) else 0)
            if B+ct(D)<=loss+1e-8:
                u=m
            else:
                lo=m
        H[D]=u
        out[D]=(u,ct(D),bound(u,D,H))
    return out


def run(loss=3,cut=16,ct=charge):
    X=table(loss=loss,cut=cut,ct=ct)
    print("loss",loss,"cut",cut,"max",max(v[0] for v in X.values()))
    for D in sorted(X):
        h,c,y=X[D]
        if h>cut:
            print(D,*(round(a,3) for a in (h,c,256/sqrt(D),y[0])),y[1])


if __name__=="__main__":
    import sys
    run(*map(float,sys.argv[1:]))
