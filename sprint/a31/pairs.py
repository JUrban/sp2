"""Secondary lower bounds on Li's pair slack."""
from common import *
import numpy as np
from itertools import product
S=10**14
pi=arb.pi()
def floor(x):
    return int(x.lower().floor().unique_fmpz())
def pos_sqrt(x):
    if x<=0:return None
    assert x>0
    return x.sqrt()
def overlap(d,e,u):
    h,k,s=d/2,e/2,(1-u*u).sqrt()
    t=(k-h*u)/s
    W=pos_sqrt(R*R-h*h-t*t)
    if W is None:return arb(0)
    def side(h,k):
        y=(k-h*u)/s
        E=h*(15*R**4-10*R**2*h**2+3*h**4)/8
        return (R**5*(h*W/(R*y)).atan()-E*(W/y).atan()
                +h*y*W*(9*R**2-5*h*h-2*y*y)/8)
    return 4*pi/15*(side(h,k)+side(k,h))
def du(d,e,u):
    h,k,s=d/2,e/2,(1-u*u).sqrt()
    t=(k-h*u)/s
    W=pos_sqrt(R*R-h*h-t*t)
    if W is None:return arb(0)
    return 4*pi/15*W**5/s
def dd(d0,d1,e,u):
    # returns derivative magnitude with c^2 from d0, endpoint from d1
    c2=R**2-(d0/2)**2
    y=(e-d1*u)/2/(1-u*u).sqrt()
    W=pos_sqrt(c2-y*y)
    if W is None:return arb(0)
    return pi/12*(3*c2**2*(W/y).atan()-y*(5*c2-2*y*y)*W)
def root(box,j,k,offset):
    # coefficients rounded UP at scale S
    (d,D),(e,E),(u,U)=box
    Y=bernpolys(ph[j],d,D,3)
    Z=bernpolys(ph[k],e,E,3)
    H=sum(hs[j:])+offset
    arr=[(Y*m*Z.transpose()).entries() for m in As]
    C=bernpolys([*G,H],u,U,28)*Mat(arr+[[Q(1)]*16])
    L=[int((v*S).ceil()) for v in C.entries()]
    assert max(map(abs,L))<2**60
    return np.array(L,dtype=np.int64).reshape(29,4,4).transpose(1,2,0)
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
    J=affine(28,U0,U1,(U-u)/2)
    for arr in (M,N,J):
        assert arr.min()>-2**55 and arr.max()<2**55
    return (X-M[:,None,None]-N[None,:,None]-J[None,None,:]).max()+T<=V
def check(box,j,lo,hi,p,depth=72,k=0,slope=False,rate=Q(225,100000)):
    assert j>=k and 0<=p<=400
    Y=root(box,j,k,(Q(1,2)-X)*rate if slope else Poly())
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
    from graph import ys,nonneg
    # Residual W rounded in hundredths of a millionth in the first few cells.
    cuts=[220,223,227,233,240,245,250,260,280,300,330,350,460]
    for f in ys:nonneg(f.derivative(),Q(22,100),Q(46,100))
    for x,y in zip(cuts,cuts[1:]):
        residual=0 if x<245 else 5 if x<280 else 35 if x<350 else 110
        h=sum(max(Q(0),f(Q(y,1000)))*c for f,c in zip(ys,[208,126,144]))/15
        extra=Q((100*h).ceil(),100)
        t=residual+extra
        interval=(Q(x,1000),Q(y,1000))
        check(((Q(2),A),(Q(2),A),interval),0,None,None,t)
        if x>=350:check(((Q(2),A),(Q(2),A),interval),0,A,B,t+140)
    for x,y,p in [(460,490,110),(490,497,25),(497,500,0)]:
        box=((Q(2),A),(Q(2),A),(Q(x,1000),Q(y,1000)))
        check(box,0,None,None,p,slope=True)
        check(box,0,A,B,p+140,slope=True)
    mid=[(A,breaks[1]),(breaks[1],breaks[2]),(breaks[2],B)]
    for j,d in enumerate(mid):
        check((d,(Q(2),A),(Q(3,10),Q(58,100))),j,A,None,70)
        check((d,(Q(2),A),(Q(34,100),Q(58,100))),j,A,B,105)
        for k,e in enumerate(mid[:j+1]):
            check((d,e,(Q(3,10),Q(62,100))),j,A,None,70,k=k)

if __name__=='__main__':all_pairs()
