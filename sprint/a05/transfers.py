"""Lower bounds from the barycentric weights of successive omissions."""
from flint import fmpq as Q
from math import isqrt
from four import integral
S0,B0,C0,A0=[Q(2*i,i+1) for i in range(4,8)]

def next_radius(q):
    return 4-4/q

def slope(n,y):
    # Uniform through squared radius y.
    assert Q(2*n,n+1)<=y<2
    t=2/y-1
    d=10**9
    r2=1-Q(2*(n-1),n)/y
    r=Q(isqrt(int(d*d*r2)),d)
    assert r*r<=r2 and 0<=n*t<=1
    return (n*n-1)*t*(r+t)/(n*r+1)

def bounds(x,y,d=16):
    C=slope(7,y)*(x-A0)
    B=slope(6,next_radius(y))*C
    S=slope(5,next_radius(next_radius(y)))*B
    f=integral(S0+S,B0+B,C0+C,x,d)
    return 10**6*f,B,C

if __name__=="__main__":
    for i in range(1750,1900,5):
        x=Q(i,1000)
        print(i,*(round(float(v),6) for v in bounds(x,x)))
