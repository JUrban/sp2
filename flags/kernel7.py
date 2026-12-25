"""One-sided quadrature of the seven dimensional flag integral."""
from math import comb,lcm,prod,factorial
from flint import fmpq as Q
from functools import lru_cache

R=Q(81,50)
S=10**14
U=2000
D=20
M=25

def node(w,m=M):
    x=w-R
    p=[x/(w-Q(2*j,j+1)) for j in range(5)]
    assert 0<min(p)<=max(p)<1
    d=lcm(*(int(t.q) for t in p))
    C=[comb(2*k,k) for k in range(m+1)]
    A=[[0]*(m+2-k) for k in range(m+1)]
    A[0][0]=1
    for v in p:
        b=int(d*v)
        for k in range(m+1):
            row=A[k]
            for j in range(1,len(row)):
                row[j]+=j*b*row[j-1]
        for k in range(m,0,-1):
            row=A[k]
            for l in range(1,k+1):
                prev=A[k-l]
                for j in range(len(row)):
                    row[j]+=C[l]*prev[j+l]
    t=sum(Q((k+6)*d*A[k][0]-A[k][1],(4*d)**k*d*factorial(k+6)) for k in range(m+1))
    return Q(315,2)*prod(p)*t

@lru_cache(None)
def endpoint(i):
    return int((S*node(Q(i,U))).floor())

@lru_cache(None)
def pair(i):
    x=Q(i,U)-R
    assert x>0
    factor=1+Q(165,64)*(1+1/(U*x))**5/(U*x)**2
    return tuple(int((endpoint(j)/factor).floor()) for j in (i,i+1))

@lru_cache(None)
def mesh(d):
    # For each of the d^2 congruent triangles use the first moment of t^2,u^2.
    # Return numerators with denominator 6d^2.
    def square(i,a):
        return 6*i*i+4*i*a+1
    points=[]
    for i in range(d):
        for j in range(i+1):
            points.append((square(i+1,-1),square(j,1)))
            if i>j:
                points.append((square(i,1),square(j+1,-1)))
    assert len(points)==d*d
    assert sum(a for a,b in points)==3*d**4 and sum(b for a,b in points)==d**4
    return points

def integral(b,c,q,d=D):
    assert Q(5,3)<=b<=c<=q<=Q(93,50)
    # Use integer arithmetic with common denominator for all node arguments.
    denom=lcm(int(b.q),int(c.q),int(q.q))
    T=int(b*denom)*6*d*d*U
    X=int((c-b)*denom)*U
    Y=int((q-c)*denom)*U
    h=denom*6*d*d
    a=0
    for i,j in mesh(d):
        k,r=divmod(T+i*X+j*Y,h)
        left,right=pair(k)
        a+=left*(h-r)+right*r
    return Q(a,2*d*d*S*h)

if __name__=="__main__":
    print('reference lower',float(integral(Q(5,3),Q(12,7),Q(37,21))))
