"""Convex minorant for the seven-dimensional, four-radius flag kernel."""
from math import comb,lcm,prod,factorial
from flint import fmpq as Q
from functools import lru_cache

R=Q(81,50)
S=10**14
U=2000
D=16
M=13
J=Q(201,100)

def node(w,m=M):
    x=w-R
    p=[x/(w-Q(2*j,j+1)) for j in range(4)]
    assert 0<min(p)<=max(p)<1
    d=lcm(*(int(t.q) for t in p))
    C=[comb(2*k,k) for k in range(m+1)]
    A=[[0]*(m+2-k) for k in range(m+1)]
    A[0][0]=1
    for v in p[:-1]:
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
    t=sum(Q(((k+5)*d-int(d*p[-1]))*A[k][0]-A[k][1],
            (4*d)**k*d*factorial(k+5)) for k in range(m+1))
    return 315*prod(p)*t

@lru_cache(None)
def kernel():
    assert int(U*R)==U*R and int(U*J)==U*J
    assert sum((R-Q(2*j,j+1))/(J-Q(2*j,j+1)) for j in range(4))>1
    vals=[0]*(int(U*R)+2)
    for i in range(len(vals),int(U*J)+1):
        gap=i-1-int(U*R)
        fac=1+Q(13,8*gap**2)*(1+Q(1,gap))**4
        vals.append(int((S*node(Q(i,U))/fac).floor()))
    hull=[]
    for i,y in enumerate(vals):
        while len(hull)>1:
            j,k=hull[-2:]
            if (y-vals[k])*(k-j)>=(vals[k]-vals[j])*(i-k): break
            hull.pop()
        hull.append(i)
    for i,j in zip(hull,hull[1:]):
        if i+1==j: continue
        dy=(vals[j]-vals[i])//(j-i)
        for k in range(i+1,j+1):
            vals[k]=min(vals[k],vals[i]+dy*(k-i))
    assert all(0<=a<=b and b-a<=c-b for a,b,c in zip(vals,vals[1:],vals[2:]))
    return vals

@lru_cache(None)
def mesh(d):
    # Cell weights and second moments of the order statistics.
    out=[]
    for i in range(d):
        for j in range(i+1):
            for k in range(j+1):
                num=[]
                w=6
                for index,x in enumerate((i,j,k)):
                    n=(i,j,k).count(x)
                    r=n-index+(i,j,k).index(x)
                    w//=r
                    num.append(60*x*x+120*x*r//(n+1)+60*r*(r+1)//((n+1)*(n+2)))
                out.append((*num,w))
    assert sum(w for i,j,k,w in out)==d**3
    assert [sum(t[index]*t[-1] for t in out) for index in range(3)]==[36*d**5,18*d**5,6*d**5]
    return out

def integral(s,b,c,q,d=D):
    assert Q(8,5)<=s<=b<=c<=q<=J
    denom=lcm(*(int(t.q) for t in (s,b,c,q)))
    h=denom*60*d*d
    T=int(s*denom)*60*d*d*U
    X=int((b-s)*denom)*U
    Y=int((c-b)*denom)*U
    Z=int((q-c)*denom)*U
    values=kernel()
    result=0
    for i,j,k,w in mesh(d):
        l,r=divmod(T+i*X+j*Y+k*Z,h)
        result+=w*(values[l]*(h-r)+values[l+1]*r)
    return Q(result,6*d**3*S*h)

if __name__=="__main__":
    assert __debug__
    for i in (175,176,178,180,185,190,195,200):
        print(i,float(integral(Q(8,5),Q(5,3),Q(12,7),Q(i,100),25)))
