"""Finite logarithmic-weight certificates. Only python-flint and the standard library."""
import argparse
import csv
from math import comb, factorial
from pathlib import Path
from flint import arb, ctx

if not __debug__: raise RuntimeError("Enable assertions")
HERE=Path(__file__).resolve().parent
T=16

def largest_root(n,k,left,right):
    """Sturm test using the leading Jacobi determinants. No numerical eigenvalue input trusted."""
    assert n>=5 and k>=2
    assert 0<left<right<arb(1)/2
    lo,hi=left+arb(1)/n,right+arb(1)/n
    prev_lo,prev_hi=arb(1),arb(1)
    for j in range(1,k):
        m=2*j+n-2
        a=arb(n-2)/(m*(m+2))
        b=arb(j*(j+n-2))/(m*m)
        assert lo>0 and hi>0
        prev_lo,lo=lo,(left+a)*lo-b*prev_lo
        prev_hi,hi=hi,(right+a)*hi-b*prev_hi
    assert lo<0<hi
    return left.union(right)

def moments(x):
    """Integrals of t^j with respect to the Gamma(4,1) law from 0 to x, j=0,...,4."""
    w=(-x).exp()
    tail=w
    m=[]
    for i in range(1,8):
        w=w*x/i
        tail+=w
        if i>=3:m.append((1-tail)*(factorial(i)//6))
    return m

def envelope(n,k,s,D):
    """Upper bound for a positive multiple of each off-diagonal integral."""
    N=n-1
    assert 0<D<4
    A=1-s*s
    B=1+n*s
    V=(4*(k*(k+n-1)-n)*A-B*B-8*s*B)/(12*A*A)
    assert V>0
    L=(1+3*s)/A
    H=3*V/2+(n-3)*(1+s*s)/(2*A*A)
    c=(1-s)/N
    h=arb(T)/N
    E=h.exp()
    Q=h.cosh()/(2*(1-s)*N)
    assert (1-s)*(-D/N).exp()>arb(1)/2
    assert h.cosh()-(1-s)*((T-D)/N).exp()<s
    assert s-c*T*E>0 and s+c*D<1
    assert Q*T<1 and L*c*D<2*h
    m=moments(arb(T))
    def cube(v,u):
        return u[3]-3*v*u[2]+3*v*v*u[1]-v*v*v*u[0]
    def bound(v):
        absolute=cube(v,m)-2*cube(v,moments(v))
        square=m[2]-2*v*m[1]+v*v*m[0]+2*D*Q*m[2]/5+3*Q*Q*m[4]/35
        return (v*m[0]-m[1]+Q*m[2]/5 + L*c*E*E*square + H*c*c*E**3*absolute)
    return bound(arb(0)).max(bound(D))

def densities(n,k,s,D):
    base=(comb(n+k-1,k)+comb(n+k-2,k-1))*((1-s)/2)**(arb(n)/2)
    ratio=2*(-D*n/(2*(n-1))).exp()
    return base,ratio,base*ratio

def check(row):
    n,k=map(int,(row['dimension'],row['degree']))
    ctx.prec=160+2*k
    s=largest_root(n,k,arb(row['left']),arb(row['right']))
    D=arb(row['D'])
    margin=envelope(n,k,s,D)
    assert margin<0,(n,margin)
    base,ratio,density=densities(n,k,s,D)
    assert 0<density<arb(row['upper'])<base<arb(row['comparison'])
    assert arb(row['upper'])<base*arb(row['ratio_upper'])<base
    return n

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('dims',nargs='*',type=int)
    args=parser.parse_args()
    with (HERE/'certificates.csv').open() as f:
        rows=list(csv.DictReader(f))
    ns=[int(r['dimension']) for r in rows]
    assert ns==list(range(97,4097))
    assert set(args.dims)<=set(ns)
    checked=0
    for r in rows:
        if args.dims and int(r['dimension']) not in args.dims:continue
        n=check(r)
        print(n,'D PASS <',r['upper'],'ratio <',r['ratio_upper'])
        checked+=1
    print('PASS',checked,'weighted density bounds')

if __name__=='__main__':main()
