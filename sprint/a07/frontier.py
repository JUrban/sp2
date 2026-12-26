"""Directed checker for a uniform D7 ordinary cell lower bound."""
import ctypes
from functools import lru_cache
from pathlib import Path
import subprocess
import tempfile

from flint import fmpq as Q, arb, ctx
import numpy as np

ctx.prec = 100
pi = arb.pi()
scale = 10**6
K = 4096
threshold = 480000
N = 1800

def lower(x):
    return int(x.lower().floor().unique_fmpz())

def upper(x):
    return int(x.upper().ceil().unique_fmpz())

@lru_cache(None)
def cosines(n):
    return np.array([10**8]+[lower(10**8*(2*pi*k/n).cos()) for k in range(1,n//2)]+[-10**8],dtype=np.int32)

@lru_cache(None)
def annulus(t):
    M=96
    result=[]
    alpha=(arb(Q(16,17)).sqrt()).acos()
    for i in range(1,t+1):
        sq=arb(1+Q(i,16*M))
        angle=(1/sq).sqrt().acos()
        coef=(1-angle/alpha)/(64*M)
        result.append((sq,angle,coef,arb(1+Q(i-1,16*M))))
    return result

@lru_cache(None)
def base(t):
    return lower(scale*(pi/4+sum(pi*f for s,a,f,p in annulus(t))))

@lru_cache(None)
def cost(i,t):
    x=arb(Q(i,K))
    val=(x.acos()-x*(1-x*x).sqrt())/4
    for s,a,f,p in annulus(t):
        c=(x/s.sqrt()).acos()
        val+=((c+a)*f).min(((x/p.sqrt()).acos()-(1/p).sqrt().acos())/(64*96)) if i>=15*K//16 else (c+a)*f
    return upper(scale*val)

@lru_cache(None)
def endpoint(u,x,a,n):
    S=min(2*K*K,2*u*u+2*x*x-K*K)
    if S==0:
        if a:return n
        d=K*K
    elif 2*a*a>S:
        d=2*K*K+(-S*(K*K-a*a))//(2*K*K-S)
    else:
        d=K*K+max((2*K*K-S)*377*a//(1000*K),(2*K*K-S)*a*a//S)
    if (u+x)**2<d:return n
    if (u+x)**2==d:return n//2
    z=Q(u*u+x*x-d,2*u*x)
    assert -1<z<1
    return lower(n*arb(z).acos()/(2*pi))

def initialize(path):
    global run
    run=ctypes.CDLL(path).run
    run.restype=ctypes.c_int
    run.argtypes=[ctypes.c_int]*5+[np.ctypeslib.ndpointer(np.int32,flags="C_CONTIGUOUS")]*6

def solve(h,u,p,q,t,boxes,it):
    cap=base(t)-cost(h,t)
    n=N
    assert h<=u and 0<=p<=q<=2896
    boxes=[(max(i,h),x,a,b) for i,x,a,b in boxes if x>=h and x*x+b*b>=p*p and
           (max(i,h)**2+a*a<=q*q or x*x+b*b>=(5792-q)**2)]
    pairs=[(b,endpoint(u,b[1],b[2],n)) for b in boxes]
    boxes=[b for b,e in pairs if e<=n//2]
    s=len(boxes)
    if not s:
        assert cap>=threshold
        return True
    if s>1800:
        print("large",h,u,p,q,t,it,s,flush=True)
        return False
    radius=np.array([b[1] for b in boxes],dtype=np.int32)
    norms=np.array([b[3] for b in boxes],dtype=np.int32)
    values=np.array([cost(b[0],t) for b in boxes],dtype=np.int32)
    ends=np.array([e for b,e in pairs if e<=n//2],dtype=np.int32)
    viable=np.zeros(s,dtype=np.int32)
    assert 0<min(values) and 2*n*max(values)<2**31 and min(ends)>0
    score=run(s,n,K,cap-threshold,5792-q,radius,norms,values,ends,cosines(n),viable)
    assert score>=0
    if cap-score>=threshold:return True
    boxes=[b for b,v in zip(boxes,viable) if v>cap-threshold]
    if it>=2 and q-p>80 and any(x*x+b*b<2896**2 for i,x,a,b in boxes):
        r=(p+q)//2
        return solve(h,u,p,r,t,boxes,it) and solve(h,u,r,q,t,boxes,it)
    if it>=3 and (u-h>max(1,256>>it) or (len(boxes)>150 and u-h>1)):
        m=(h+u)//2
        return solve(h,m,p,q,t,boxes,it) and solve(m,u,p,q,t,boxes,it)
    if it>=5 and q-p>10 and len(boxes)>100:
        r=(p+q)//2
        return solve(h,u,p,r,t,boxes,it) and solve(h,u,r,q,t,boxes,it)
    next_boxes=[]
    for i,x,j,b in boxes:
        R=[i,x]; W=[j,b]
        if x-i>1:R.insert(1,(x+i)//2)
        if b-j>8 and (it<=1 or b-j>max(16,12*(x-i))):W.insert(1,(b+j)//2)
        next_boxes.extend((i1,x1,j1,b1) for i1,x1 in zip(R,R[1:]) for j1,b1 in zip(W,W[1:]))
    if boxes!=next_boxes and it<11:return solve(h,u,p,q,t,next_boxes,it+1)
    if u-h>1:
        m=(h+u)//2
        return solve(h,m,p,q,t,boxes,it) and solve(m,u,p,q,t,boxes,it)
    if q-p>1:
        r=(p+q)//2
        return solve(h,u,p,r,t,boxes,it) and solve(h,u,r,q,t,boxes,it)
    print("FAILED",h,u,p,q,t,it,s,cap-score,boxes[:5],flush=True)
    return False

if __name__=="__main__":
    assert __debug__ and 7*377**2<=10**6
    with tempfile.TemporaryDirectory() as folder:
        path=folder+"/path.so"
        subprocess.run(["c++","-std=c++17","-O3","-shared","-fPIC",
                        Path(__file__).with_name("frontier.cpp"),"-o",path],check=True)
        initialize(path)
        for h in range(2048,2897,16):
            u=min(h+16,2897)
            m=K//16
            boxes=[(i,min(K,i+m),j,j+4*m) for i in range(h,K,m) for j in range(0,K,4*m)]
            t=54 if h<2144 else 0
            ok=solve(h,u,h,2896,t,boxes,0)
            assert ok
            print(h,u,t,"proved",threshold,flush=True)
