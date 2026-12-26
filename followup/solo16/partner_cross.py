"""Independent check of partner.md. Exact arithmetic, including subdivisions."""
from pathlib import Path
from math import comb,factorial as fac,lcm
from fractions import Fraction
from itertools import combinations
from functools import lru_cache
import sys,json
import numpy as np
from flint import fmpq as Q,fmpq_poly as P,fmpq_mpoly_ctx
from even_check import need,positive_ray,polynomials

x=P([0,1])
M=fmpq_mpoly_ctx.get(("A","B","C"))
A,B,C=M.gens()

def gram(block):
    need(block==list(map(list,zip(*block))))
    a=[[Q(q) for q in row] for row in block]
    while a:
        need(a[0][0]>0)
        a=[[a[i][j]-a[i][0]*a[0][j]/a[0][0] for j in range(1,len(a))]
            for i in range(1,len(a))]

def basis(q,k,T):
    t=(2*q-2-T)/T
    return [sum((-1)**i*comb(j,2*i)*t**(j-2*i)*(1-t**2)**i for i in range(j//2+1)) for j in range(k)]

def quad(block,v,w):
    return sum(a*sum(b*c for b,c in zip(row,w)) for a,row in zip(v,block))

def local_charge(b,terms,mid,t):
    v=b[0]*(16 if mid<Q(7,4) else 97-48*t if mid<2 else 9-4*t if mid<Q(9,4) else 0)
    for wi,(tau,h) in zip(b[1:],terms):
        if mid<2-tau:v+=wi*Q(h+1,2)
        elif mid<2+tau:v+=wi
    return v

def univar(q):
    # Test on [0,1] via t=y/(1+y).
    v=q.numer().coeffs()
    n=len(v)-1
    return positive_ray([sum(int(v[j])*comb(n-j,i-j) for j in range(i+1)) for i in range(n+1)])[0]

def fourier(z,T,b,terms,G,k):
    p,h=polynomials(z)
    need(h[0]>0)
    print("Rays",positive_ray(h),positive_ray([-int(v) for v in P(p)(36+x).coeffs()]))
    H=P(p)(16*x)*Q(2**17-2,fac(len(z)+6)//fac(7))
    v=basis(x,k,T)
    D=sum(quad(g,v,v) for g in G[1:])/2+(quad(G[0],[1]+v,[1]+v)-G[0][0][0])/2
    pts=sorted({Q(1),1+T,Q(7,4),Q(2),Q(9,4)}|{2+sg*t for t,i in terms for sg in (-1,1)})
    # Test (weight - diagonal)*exp(8s) >= H(s) with H here the polynomial factor.
    d=110
    E=P([Q(8**i,fac(i)) for i in range(d+1)])
    err=Q(18**(d+1),fac(d+1))/(1-Q(18,d+2))
    for l,r in zip(pts,pts[1:]):
        s=l+(r-l)*x
        w=P([])+local_charge(b,terms,(l+r)/2,s)
        if l<1+T:w-=D(s)
        print("Interval",l,r,univar(w*E(s)-H(s)-err*sum(abs(a) for a in w.coeffs())))
    return H

def long_value(H,s0,s1):
    # Positive-exponential reciprocal at midpoint, then Taylor in displacement.
    m=(s0+s1)/2
    h=(s1-s0)/2
    need(h<=Q(1,4) and m<=7)
    a=8*m
    e=sum(a**j/fac(j) for j in range(185))
    e1=e+a**185/fac(185)/(1-a/186)
    d=36
    f=H(m+h*x)
    exp=P([(-8*h)**j/(fac(j)*e) for j in range(d+1)])
    # exp(2)<9. Use Taylor's remainder formula on [-2,2].
    err=9*((1/e-1/e1)+(8*h)**(d+1)/(fac(d+1)*e))*sum(abs(v) for v in f.coeffs())
    vals=(f*exp).coeffs()
    while len(vals)>1 and abs(vals[-1])<1:
        err+=abs(vals.pop())
    # Raise the polynomial by the error and by the cost of truncating to integers.
    q=P([int(v) for v in vals])+len(vals)+1+int(err)
    return q(2*x-1)

def strips(T,terms):
    # Take all polygons in (a,b) by halfspace intersection.
    # Split b at the heights of all vertices in a polygon.
    cuts=sorted({Q(2),Q(9,4),3+4*T}|{2+t for t,h in terms}|
                {Q(i,2) for i in range(5,15) if i<2*(3+4*T)})
    for low,high in zip(cuts,cuts[1:]):
        for left,right in [(4,4+2*T),(4+2*T,4+4*T)]:
            for short in [True,False]:
                # lower and upper bounds on a as functions of b
                lowers=[P([1 if short else 2]),left-x]
                uppers=[right-x,x]+([P([2])] if short else [])
                vertices={low,high}
                for g,f in combinations(lowers+uppers,2):
                    q=g-f
                    if q.degree()==1:
                        h=-q[0]/q[1]
                        if low<h<high and max(v(h) for v in lowers)<=min(v(h) for v in uppers):
                            vertices.add(h)
                v=sorted(vertices)
                for l,r in zip(v,v[1:]):
                    mid=(l+r)/2
                    c=max(lowers,key=lambda q:q(mid))
                    d=min(uppers,key=lambda q:q(mid))
                    if c(mid)>=d(mid):continue
                    for y in (l,r):
                        need(c(y)==max(t(y) for t in lowers) and d(y)==min(t(y) for t in uppers) and c(y)<=d(y))
                    b=l+(r-l)*A
                    lo=c[0]+c[1]*b
                    hi=d[0]+d[1]*b
                    a=lo+B*(hi-lo)
                    # r+s=(a+b)/2. Fill the half-square r<=s.
                    total=(a+b)/2
                    partial=1 if left==4 else total-1-T
                    small=partial+(total/2-partial)*C
                    yield small,total-small,b,l,r,short

def spherical(G,k,T):
    # Direct substitution of the two squared lengths and b in the kernel.
    v,w=basis(A,k,T),basis(B,k,T)
    p=len(G)-1
    dot=C-A-B
    denom=4*A*B
    total=0
    for i,block in enumerate(G):
        g=[row[-k:] for row in block[-k:]]
        # C^(7)_(2i)(t) / C^(7)_(2i)(1) by the binomial formula.
        angular=sum(Q((-1)**j*fac(6+2*i-j)*2**(2*i-2*j),fac(6)*fac(j)*fac(2*i-2*j)*comb(13+2*i,13))
                    *dot**(2*i-2*j)*denom**(p-i+j) for j in range(i+1))
        total+=quad(g,v,w)*angular
    return total

@lru_cache(None)
def matrices(n):
    def make(fn):
        return np.array([[fn(i,j) for j in range(n+1)] for i in range(n+1)],dtype=object)
    m=make(lambda i,j:comb(n-j,i-j) if i>=j else 0)
    lo=make(lambda i,j:comb(n-j,i-j)<<(n-i) if i>=j else 0)
    hi=make(lambda i,j:comb(j,i)<<i if j>=i else 0)
    return m,lo,hi

def apply(t,mat,axis):
    a=t.swapaxes(axis,0)
    return (mat@a.reshape((len(a),-1))).reshape(a.shape).swapaxes(axis,0)

def box(q):
    terms=q.to_dict()
    den=lcm(*(int(v.denominator) for v in terms.values()))
    ds=list(map(int,q.degrees()))
    a=np.zeros(tuple(1+d for d in ds),dtype=object)
    for pos,c in terms.items():a[pos]=int(c*den)
    norm=np.ones(a.shape,dtype=object)
    for j,d in enumerate(ds):
        a=apply(a,matrices(d)[0],j)
        norm.swapaxes(j,2)[:]*=np.array([comb(d,i) for i in range(d+1)],dtype=object)
    def visit(a,depth):
        if a.min()>=0:return 1
        need(depth<95 and min(a[np.ix_(*[[0,d] for d in ds])].flat)>=0,"failed cube",depth)
        # Heuristic axis selection. For a failed test, make an exact split on that axis.
        pos=np.unravel_index(a.argmin(),a.shape)
        def spread(j):
            s=list(pos);s[j]=slice(None);s=tuple(s)
            vals=[Fraction(v,w) for v,w in zip(a[s],norm[s])]
            return max(vals)-min(vals)
        axis=max(range(3),key=spread)
        return sum(visit(apply(a,m,axis),depth+1) for m in matrices(ds[axis])[1:])
    return visit(a,0)

def check(data):
    z,G,b=(data[j] for j in ('z','G','b'))
    T=Q(data['T'])
    k=len(G[0])-1
    terms=[(Q(t),h) for t,h in data['terms']]
    need(k>0 and 0<T<1 and all(0<t<=T and t<=Q(1,4) and h>0 and type(h)==int for t,h in terms))
    need(len(b)==1+len(terms) and min(b)>=0 and all(type(v)==int for v in b+z))
    for i,g in enumerate(G):
        size=k+int(i==0)
        need(len(g)==size and all(len(row)==size and all(type(v)==int for v in row) for row in g))
        gram(g)
    print("Schur complements pass",len(G))
    H=fourier(z,T,b,terms,G,k)
    K=spherical(G,k,T)
    ct=0
    for r,s,B2,l,u,short in strips(T,terms):
        mid=(l+u)/2
        cost=sum(Q(w,h) for (t,h),w in zip(terms,b[1:]) if mid<2+t)
        if short:
            cost+=sum(v*A**i for i,v in enumerate(long_value(H,l,u).coeffs()))-local_charge(b,terms,mid,B2)
        q=-K.compose(r,s,B2)-cost*(4*r*s)**(len(G)-1)
        n=box(q)
        ct+=n
        print("b interval",l,u,"short",short,"boxes",n)
    den=sum(v*(-1)**i for i,v in enumerate(z))
    budget=Fraction(G[0][0][0],131070)+sum(z)+16*b[0]+sum(Fraction((h+1)*w,2) for (_,h),w in zip(terms,b[1:]))
    val=Fraction(256,40320*den)*budget
    need(0<val<Fraction(data['claim']))
    print("Verified",ct,"boxes and lattice bound",val,"<",data['claim'])

if __name__=="__main__":
    path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("partner.json")
    check(json.loads(path.read_text()))
