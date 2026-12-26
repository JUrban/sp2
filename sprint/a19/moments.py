"""Nonnegative Catalan and simplex moments, scaled to integer recurrences."""
from math import comb, factorial, lcm, prod
from functools import lru_cache
from flint import fmpq as Q

@lru_cache(None)
def tables(n,m):
    L=lcm(*range(1,2*m+n+1))
    steps=[]
    for j in range(n-1,-1,-1):
        steps.append([[comb(k,i)*(L//(2*k+n-j if j else 1)) for i in range(k+1)] for k in range(m+1)])
    D=10**14
    assert all(comb(2*k+n,k)*n%(2*k+n)==0 for k in range(m+1))
    coeffs=[comb(2*k+n,k)*n//(2*k+n)*D**(m-k) for k in range(m+1)]
    return L,D,steps,coeffs

def catalan(n,y,R,b,c,m=14):
    if y<=R: return Q(0)
    d=[y-Q(2*j,j+1) for j in range(n-2)]+[y-b,y-min(c,R)]
    assert all(t>=y-R for t in d) and all(t>u for t,u in zip(d,d[1:]))
    L,D,steps,coeffs=tables(n,m)
    length=y-R
    E=[1]+[0]*m
    for j in range(n-1,-1,-1):
        scaled=D*length/4*(1/d[j]-(1/d[j-1] if j else 0))
        v=int(scaled)
        assert 0<=v<=scaled
        powers=[v**k for k in range(m+1)]
        E=[sum(a*powers[k-i]*E[i] for i,a in enumerate(row))
           for k,row in enumerate(steps[n-1-j])]
    assert E[0]*factorial(n-1)==L**n
    series=Q(sum(a*b for a,b in zip(E,coeffs))*factorial(n-1),D**m*L**n)
    return (1+max(0,c-R)/length)*(length/2)**n*series/prod(d)

# The m=n-1 kernel factors into a function of W and the last ratio involving b.
@lru_cache(maxsize=131072)
def strip_kernel(n,R,W,order=6):
    m=n-1
    assert W>R>Q(2*(m-2),m-1)
    D=10**10
    seq=[int(D*(W-R)/(W-Q(2*j,j+1))) for j in range(m-1)]
    coeff=[comb(2*k,k) for k in range(order+1)]
    A=[[0]*(order+1-k) for k in range(order+1)]
    A[0][0]=1
    for v in seq:
        # Add an exponential variable of mean v to the partial sums.
        for row in A:
            for j in range(1,len(row)):
                row[j]+=j*v*row[j-1]
        # Multiply by the next inverse square root.
        for k in range(order,0,-1):
            row=A[k]
            for l in range(1,k+1):
                prev=A[k-l]
                for j in range(len(row)):
                    row[j]+=coeff[l]*prev[j+l]
    full=factorial(m+order)
    numerator=sum(A[k][0]*(4*D)**(order-k)*(full//factorial(m+k))
                  for k in range(order+1))
    value=Q(factorial(n)*prod(seq)*numerator,2**m * D**(m-1)*(4*D)**order*full)
    return Q(int(value*10**17),10**17)

def strip(n,y,R,b,c,N=20):
    assert b<R<=c<=y
    total=0
    for i in range(N):
        W=c+(y-c)*Q(3*i*i+3*i+1,3*N*N)
        w=Q(int(10**6*W),10**6)
        if w>R:
            total+=int(10**17*strip_kernel(n,R,w)*(W-R)/(W-b))
    return Q(total,10**17*N)
