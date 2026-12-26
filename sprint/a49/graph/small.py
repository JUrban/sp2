"""Finite bridge for the cube-root estimate. Only use a57 for trial vectors."""
from pathlib import Path
from math import comb,isqrt
from fractions import Fraction
from runpy import run_path
from intervals import asbox as R,log,cube_root,PI,LOG2

trial=run_path(str(Path(__file__).parents[2]/"a57/finite.py"))["trial"]
target=(log(2*PI)-1)/2


def harmonic(dim,t):
    return comb(dim+t-1,t)-(comb(dim+t-3,t-2) if t>=2 else 0)


def directed(x,y,b,r,sign):
    """Numerator and denominator of one directed probability, doubled lengths."""
    return ((x+sign*r)*((x+sign)**2-b*b),2*x*(x*x-y*y))


def score(n):
    k,v=trial(n)
    assert type(k) is int and v
    assert all(type(i) is type(j) is type(t) is int and t>0 and i>=k>=j>=0
               for (i,j),t in v.items())
    if n>=1000:
        assert all(3*(i+j+1)<=n-4 for i,j in v)
    low=min(i for i,j in v)
    high=max(i for i,j in v)
    H={high:harmonic(n,high)}
    for i in range(high,low,-1):
        H[i-1],r=divmod(H[i]*(n+2*i-4)*i,(n+2*i-2)*(n+i-3))
        assert not r
    assert H[low]==harmonic(n,low)
    J={j:harmonic(n-2,j) for j in {b for a,b in v}}
    b=2*k+n-3
    r=n-4
    norm=weight=cost=0
    for (i,j),t in v.items():
        X=2*i+n-2
        Y=2*j+n-4
        D,rem=divmod(H[i]*J[j]*(X*X-Y*Y),X*X-r*r)
        assert not rem and D>0
        norm+=t*t
        cost+=t*(1+isqrt(D<<48))
        for x,y,z in ((X,Y,v.get((i+1,j),0)),(Y,X,v.get((i,j+1),0))):
            if z:
                a1,d1=directed(x,y,b,r,1)
                a2,d2=directed(x+2,y,b,r,-1)
                assert a1*d1>0 and a2*d2>0
                weight+=2*t*z*isqrt(((a1*a2)<<96)//(d1*d2))
    q=R(Fraction(weight,norm<<48))
    assert 0<q<R(".95")
    logP=2*log(cost)-48*LOG2-log(norm*harmonic(n-1,k))
    if n<1000:
        # Use the same elementary exponential relaxation as for n>=1000
        # and a common upper bound for the annular correction.
        assert n>=128 and 9**128*10**5<10**128
        radial=1+log(n+2)-LOG2-log(1-R("0.00001"))
    else:
        radial=1+log(n+2)-log("3.76")
    return (n*(target+log((1-q)/2)/2)+radial+logP)/cube_root(n)


def audit():
    worst=R(0)
    for n in range(1,128):
        b=log(2*n)-n*LOG2/2
        s=(n*target+min(b,R(0),key=lambda x:x.hi))/cube_root(n)
        assert s<R("2.98")
        if s.hi>worst.hi:
            worst=s
            where=n
    print("Trivial and Rankin upper bound at",where,worst,flush=True)
    worst=R(0)
    for n in range(128,5000):
        s=score(n)
        assert s<R("2.796"),(n,s)
        if s.hi>worst.hi:
            worst=s
            where=n
    print("Largest finite upper bound at",where,worst)


if __name__=="__main__":
    audit()
