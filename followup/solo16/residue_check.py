"""Exact independent-of-optimization lattice bound, see residue.md."""
from fractions import Fraction as Q
from math import comb,factorial,gcd
from pathlib import Path
import json,sys
from even_check import need,positive_ray,polynomials

N=65535

def gegen(k):
    # Monomial coefficients in t of P_k in dimension 16.
    a,b=[Q(1)],[Q(0),Q(1)]
    if k==0:return a
    for j in range(1,k):
        a,b=b,[(Q(2*j+14,j+14)*x-Q(j,j+14)*y)
            for x,y in zip([0]+b,a+[0,0])]
    return b

def expand(v):
    # Input polynomial in squared inner product. Return coefficients on P_0,P_2,...
    v=list(v); res=[None]*len(v)
    for j in range(len(v)-1,-1,-1):
        col=gegen(2*j)[::2]
        res[j]=v[j]/col[j]
        for i,x in enumerate(col):v[i]-=x*res[j]
    need(not any(v))
    return res

def restrict(t):
    h=(1-Q(1,2)/(1+t))**2
    v=Q(1,16)
    F=expand([0,-h*v*v,v*v+2*h*v,-h-2*v,1])
    need(min(F)>0 and sum(F)/F[0]<6000)
    return h

def weights(t,a,V):
    need(0<t<=Q(3,50) and t*t/4<a<1)
    h=restrict(t)
    m=expand([1,-4-2/a,8/a+1/a**2,-4/a**2])
    w=expand([0,4,-8/a,4/a**2])
    need(max(m)<0)
    r=[-x*x/y for x,y in zip(w,m)]
    mon=[Q(0)]*4
    for j,b in enumerate(r):
        for i,z in enumerate(gegen(2*j)[::2]):
            mon[i]+=z*b
    cap=sum(max(0,x)*h**i for i,x in enumerate(mon))
    den=2*(1-t*t)*(1-t*t/(4*a))**2
    A=-m[0]*V*V/den
    B=(2*m[0]*V-sum(m))/den
    C=(2*w[0]*V-2*sum(w)+t*(sum(r)+6000*cap))/den
    return A,B,C

def toints(poly):
    mult=1
    for x in poly:mult=mult*x.denominator//gcd(mult,x.denominator)
    return [int(x*mult) for x in poly]

def finite(poly,l,r):
    # Substitute l+(r-l)u, convert to degree d Bernstein, and bisect.
    poly=toints(poly)
    d=len(poly)-1
    k=l.denominator*r.denominator
    a,b=int(l*k),int((r-l)*k)
    v=[b**i*factorial(i)*factorial(d-i)*sum(
          comb(j,i)*poly[j]*k**(d-j)*a**(j-i) for j in range(i,d+1)) for i in range(d+1)]
    v=[sum(comb(j,i)*v[i] for i in range(j+1)) for j in range(d+1)]
    def test(budget,block):
        if min(block)>=0:return 1
        need(budget>0 and block[0]>=0 and block[-1]>=0,l,r)
        lo,hi=[],[]
        for j in range(d+1):
            lo.append(block[0]<<(d-j))
            hi.append(block[-1]<<(d-j))
            block=[x+y for x,y in zip(block,block[1:])]
        return test(budget-1,lo)+test(budget-1,hi[::-1])
    return test(65,v)

def check(data):
    t,a,u,V=Q(data['tau']),Q(data['a']),data['u'],data['V']
    s,z,b,c=data['s'],data['z'],data['b'],data['c']
    need(all(type(k) is int for k in z+[s,b,c,u,V]))
    need(b>=0 and c>=0 and u>0 and s==16 and 0<len(z)<=87)
    A,B,C=weights(t,a,V)
    print("A B C rational upper thousandths",*[-int((-v*1000)//1) for v in (A,B,C)])
    p,h=polynomials(z)
    d=len(z)-1
    need(h[0]>0)
    tail=[-sum(comb(j,i)*p[j]*36**(j-i) for j in range(i,d+1)) for i in range(d+1)]
    print("Frequency and physical rays",positive_ray(h),positive_ray(tail))
    v=Q(u+1,2)
    def line(x):
        # Coefficients in t=|x|^2 of the pair budget W.
        if x<Q(7,4):lo,sl=16*b,0
        elif x<2:lo,sl=97*b,-48*b
        else:lo,sl=9*b,-4*b
        if x<2-t:lo+=v*c
        elif x<=2+t:lo+=c
        if x<1+t:
            lo-=c*(B-C)/u
            sl-=c*C/u
        return Q(lo),Q(sl)
    cut=[Q(1),1+t,Q(7,4),2-t,Q(2),2+t,Q(9,4)]
    # Uniform E_86(y) error at 0<=y<=18.
    deg=86
    E=[Q(1,(2**i)*factorial(i)) for i in range(deg+1)]
    err=Q(1,10**20)
    need(Q(18**(deg+1),factorial(deg+1))/(1-Q(18,deg+2))<err)
    fac=factorial(7+d)//factorial(7)
    leaves=[]
    for l,r in zip(cut,cut[1:]):
        lo,sl=line((l+r)/2)
        mx=max(abs(lo+l*sl),abs(lo+r*sl))
        F=[fac*(lo*x+sl*y/s) for x,y in zip(E+[0],[0]+E)]
        F[0]-=fac*mx*err
        for i,j in enumerate(p):F[i]-=2*N*j
        leaves.append(finite(F,s*l,s*r))
    print("Weighted intervals, Bernstein leaves",leaves)
    budget=16*b+c*(v+A/(u*N))
    bound=Q(s,8)**8*(p[0]+fac*budget)/h[0]/factorial(8)
    print("Strict upper bound",int(bound*10**15)+1,"/ 10^15")
    if 'claim' in data:need(bound<Q(data['claim']))
    return bound

if __name__=="__main__":
    path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('residue.json')
    check(json.loads(path.read_text()))
