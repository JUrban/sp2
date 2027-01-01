"""Explore which exterior bounds are needed in the reverse determinant proof."""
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


def capacity(D,case):
    b=1+isqrt(255//D)
    if D in (4,16,64) and case:return 25.6
    if D==8:b=8
    elif D==12:b=6
    elif D==17:b=5
    elif D in range(29,41):b=4
    elif D in range(65,88):b=3
    return min(1,2/b)*256/sqrt(D)


def sCost(h,d,k):
    s=0
    r=h-d
    t=1
    while r>1e-10:
        y=min(2*d,r)
        s+=y*sin(pi*t/k)
        r-=y;t+=1
        if t>k:raise ValueError((h,d,k))
    return s


def possible(h,c,T,C,extra=0):
    if c>C*3/4 and extra>=0:pass
    if not c>1/h+1e-9:return False,"."
    if h>C*.75:return True,"high"
    m=max(T)
    if m>=h:return False,"."
    # simple graph
    if (h-m)**2*(c-1/h)>16*h:return True,"G"
    # energy
    f=4.5 if m/h<=2/3 else h*h/(m*(h-m))
    if (2+sqrt(max(0,(C/h-1)*f)))**2<h*c-1:return True,"E"
    if not extra:return False,"."
    k0=len(T)+1
    s0=h**.5/(c-1/h)**.5
    t0,t1=0.,1.
    for k,x in enumerate(T,2):
        if k*x<h-1e-9:continue
        g=(h-x)**2/16
        s=sCost(h,x,k)**2 if k<k0 else 0
        if max(s,g)<s0**2:return False,"."
        if g>s:t0=max(t0,(s0**2-s)/(g-s))
        elif s>g:t1=min(t1,(s-s0**2)/(s-g))
        if t0>t1:return False,"."
    return True,"mixed"


def table(b,low=6.5,extra=0,case=0):
    H={};modes={}
    for D in range(int((256/low)**2),0,-1):
        if D%4>=2:continue
        C=256/sqrt(D)
        u=min(b,capacity(D,case))
        cost=31.96-b-charge(D)
        T=[H.get(D*k*k,C/k) for k in range(2,64)]+[C/64]
        lo=low-0.1
        mode='cap'
        if cost>=-1e-8 and u>C*.75:
            u=C*.75;mode="high"
        while u-lo>.002:
            x=(u+lo)/2
            good,how=possible(x,cost,T,C,extra)
            if good: u=x;mode=how
            else:lo=x
        H[D]=u;modes[D]=mode
    return H,modes


if __name__=="__main__":
    import sys
    extra,case=map(int,sys.argv[1:3])
    from collections import Counter
    for z in sys.argv[3:]:
        b=float(z)
        X,M=table(b,extra=extra,case=case)
        d=max(X,key=X.get)
        print(b,d,round(X[d],4),*[round(X[i],3) for i in [1,4,9,16,25,36,64]],Counter(M.values()),flush=True)
