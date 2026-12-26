"""Directed integer tables. Check both endpoints used by near.cpp."""
from far import K,pi,Q,arb,upper,lower
import numpy as np

def cost(i,h,A):
    if i>=h:
        return 0
    x=arb(Q(i,K))
    y=arb(Q(h,K))
    return ceil_checked(A/4*(y*y*(x/y).acos()-x*(y*y-x*x).sqrt()))

def ceil_checked(x):
    c=upper(x)
    assert x.lower()>=c-1
    return c

def cosine(k,A,N):
    x=A*(2*pi*k/N).cos()
    c=lower(x)
    if 4*k%N==0:
        assert c<= [A,0,-A,0][4*k//N%4] <=c+1
    elif 6*k%N==0:
        assert c<= [A,A//2,-A//2,-A,-A//2,A//2][6*k//N%6] <=c+1
    else:
        assert x.upper()<=c+1
    return c

def tables(N,A,hs):
    cs=np.array([cosine(k,A,N) for k in range(N+1)],dtype=np.int32)
    co=np.array([[cost(k,h,A) for k in range(2*K)] for h in hs],dtype=np.int32)
    se=np.array([[ceil_checked(A*pi*Q(h*h*j,4*K*K*N)) for j in range(N+1)] for h in hs],dtype=np.int32)
    return cs,np.array(hs,dtype=np.int32),co,se

if __name__=='__main__':
    tables(1024,10**8,[8684,8520,8274,8847])
    print("ok")
