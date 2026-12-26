"""Checks a transfer inequality by subdivision of Li's D6 pair slack.
Integer Bernstein subdivision adapted from a31/pairs.py.
"""
from common import *
import numpy as np
from itertools import product
S=10**14
pi=arb.pi()
def floor(x):
    return int(x.lower().floor().unique_fmpz())
def overlap(d,e,u):
    h,k,s=d/2,e/2,(1-u*u).sqrt()
    t=(k-h*u)/s
    W=R2-h*h-t*t
    if W<=0:return arb(0)
    assert W>0
    def side(h,k):
        lo=(k-h*u)/(h*s)
        hi=(R2/h**2-1).sqrt()
        def G(z):
            return (R2**3*z.atan()-3*R2**2*h**2*z+3*R2*h**4*(z+z**3/3)
                    -h**6*(z+2*z**3/3+z**5/5))
        return G(hi)-G(lo)
    return pi**2/12*(side(h,k)+side(k,h))
def du(d,e,u):
    h,k,s=d/2,e/2,(1-u*u).sqrt()
    t=(k-h*u)/s
    W=R2-h*h-t*t
    if W<=0:return arb(0)
    assert W>0
    return pi**2/12*W**3/s
def dd(d0,d1,e,u):
    # returns derivative magnitude with c^2 from d0, endpoint from d1
    C=R2-(d0/2)**2
    y=(e-d1*u)/2/(1-u*u).sqrt()
    if C<=y*y:return arb(0)
    assert C>y*y
    return pi**2/4*(C*C*C.sqrt()*8/15-C*C*y+2*C*y**3/3-y**5/5)
def root(box,j,k,offset,law=False):
    # coefficients rounded UP at scale S
    (d,D),(e,E),(u,U)=box
    Y=bernpolys(ph[j],d,D,3)
    Z=bernpolys(ph[k],e,E,3)
    H=sum(hs[j:])+offset
    arr=[(Y*m*Z.transpose()).entries() for m in As]
    C=bernpolys([*G,H],u,U,24)*Mat(arr+[[Q(1)]*16])
    if law:
        h=X-Q(1,2)
        l=Q(315,10000)+Q(4,5)*h
        D0=[(a+b-4)/4 for a,b in product([d+(D-d)*i/3 for i in range(4)], [e+(E-e)*i/3 for i in range(4)])]
        C+=bernpolys([l*(x-h) for x in D0],u,U,24)
    L=[int((v*S).ceil()) for v in C.entries()]
    assert max(map(abs,L))<2**60
    return np.array(L,dtype=np.int64).reshape(25,4,4).transpose(1,2,0)
def split(X,d):
    B=X.swapaxes(0,d).copy()
    N=len(B)
    l,r=np.empty_like(B),np.empty_like(B)
    for i in range(N):
        l[i],r[N-1-i]=B[0],B[-1]
        B=(B[1:]+B[:-1]+1)>>1
    return l.swapaxes(0,d),r.swapaxes(0,d)
def affine(n,g0,g1,r):
    # gradient interval [g0,g1], coordinate half width r
    return np.array([floor((g0 if 2*i>n else g1)*r*Q(2*i-n,n)*S)
                     for i in range(n+1)],dtype=np.int64)
def bound(X,box,target):
    # target in millionths
    T=int((Q(target)*(S//10**6)).ceil())
    if X.max()+T<=0:return True
    b=[(arb(lo),arb(hi)) for lo,hi in box]
    (d,D),(e,E),(u,U)=b
    q=overlap(D,E,u)
    if X.max()+T<=floor(q*S):return True
    m=[(x+y)/2 for x,y in b]
    V=floor(overlap(*m)*S)
    U0,U1=du(D,E,u),du(d,e,U)
    A0,A1=-dd(d,D,e,U),-dd(D,d,E,u)
    B0,B1=-dd(e,E,d,U),-dd(E,e,D,u)
    M=affine(3,A0,A1,(D-d)/2)
    N=affine(3,B0,B1,(E-e)/2)
    J=affine(24,U0,U1,(U-u)/2)
    for arr in (M,N,J):
        assert arr.min()>-2**55 and arr.max()<2**55
    return (X-M[:,None,None]-N[None,:,None]-J[None,None,:]).max()+T<=V
def check(box,j,lo,hi,p,depth=72,k=0,offset=Poly(),law=False):
    assert j>=k and 0<=p<=400
    Y=root(box,j,k,offset,law)
    def cosine(d,e,t):
        return (d*d+e*e-t*t)/(2*d*e)
    seen=0
    def rec(X,b,n):
        nonlocal seen
        seen+=1
        (d,D),(e,E),(u,U)=b
        if lo and cosine(D,E,lo)<u:return
        if hi and cosine(d,e,hi)>U:return
        if bound(X,b,p):return
        if n==0:
            print(b,p,flush=True)
            raise RuntimeError(b)
        axis=max(range(3),key=lambda i:(b[i][1]-b[i][0])*(2 if i==2 else 1))
        m=sum(b[axis])/2
        l,r=split(X,axis)
        rec(l,b[:axis]+((b[axis][0],m),)+b[axis+1:],n-1)
        rec(r,b[:axis]+((m,b[axis][1]),)+b[axis+1:],n-1)
    rec(Y,box,depth)
    print('pair',box,j,lo,hi,p,'boxes',seen,flush=True)

def all_pairs():
    near=(Q(2),A)
    med=[(A,breaks[1]),(breaks[1],breaks[2]),(breaks[2],B)]
    for a,b,v in [(-100,-91,50),(-91,-87,4),(-87,20,0),(20,22,Q(6,10)),(22,25,Q(56,10)),(25,26,Q(189,10)),(26,30,20),(30,48,55),
                  (48,49,45),(49,50,0),(50,51,0)]:
        offset=Poly()
        if a==48:offset=(Q(1,2)-X)*Q(7,10000)
        if a==49:offset=(Q(1,2)-X)*Q(47,10000)
        if a==50:offset=(X-Q(1,2))/1000
        check((near,near,(Q(a,100),Q(b,100))),0,None,None,v+Q(8,1000),offset=offset,law=(a==50))
    check((near,near,(Q(36,100),Q(51,100))),0,A,B,240)
    for j,d in enumerate(med):
        check((d,near,(Q(31,100),Q(58,100))),j,A,None,135)
        for k,e in enumerate(med[:j+1]):
            check((d,e,(Q(31,100),Q(62,100))),j,A,None,90,k=k)
if __name__=='__main__':all_pairs()
