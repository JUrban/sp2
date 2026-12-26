"""D6 symmetric polynomial tensors. Independent upper Bernstein enclosures."""
from core import *
import numpy as np
from itertools import product
from collections import Counter
from math import frexp, ceil

scale = 2**59

def symmetric_power(layers,basis):
    # Rows flatten (first,second) argument, with powers along all three axes.
    n = len(layers[0])-1
    N = n+1
    coeffs = M(N*N,N)
    for layer in layers:
        for l,m in enumerate(layer):
            f = harmonic(5,l)
            for p in range(l//2+1):
                s = l-2*p
                for a in range(s+1):
                    proj = (1-X**2)**p*X**a
                    v = [proj*b for b in basis[:len(layer)-l]]
                    assert all(p.degree()<=n for p in v)
                    v = M([[p[i] for p in v] for i in range(N)])
                    slab = v*m*v.transpose()
                    h = f[s]*comb(s,a)*(-1)**a
                    for i,x in enumerate(slab.entries()):
                        coeffs[i,s-a] += h*x
    val = M(N*N,N)
    for a,b,d in product(range(N),repeat=3):
        assert coeffs[N*a+b,d]==coeffs[N*b+a,d]
        val[N*a+b,d] = (coeffs[N*a+b,d]+coeffs[N*a+d,b]+coeffs[N*b+d,a])/3
    return val

@cache
def li(j):
    return symmetric_power(B[j:],L)

def transform(power,box):
    N = power.ncols()
    assert power.nrows()==N**2
    for a,b in box:
        V = tensor([X**k for k in range(N)],a,b,N-1)
        power = (V*M(N,N*N,power.entries())).transpose()
    return np.array(power.entries(),dtype=object).reshape((N,N,N))

def up(T,S):
    out = [int((v*S).ceil()) for v in T.ravel()]
    dtype = np.int64 if max(map(abs,out))<2**62 else object
    return np.array(out,dtype=dtype).reshape(T.shape)

def root_tensor(j,lo,hi):
    T = transform(li(j),[(lo,hi)]*3)
    print('root tensor',j,lo,hi,'degree',len(T)-1,'range',float(min(T.ravel())),float(max(T.ravel())),flush=True)
    return up(T,scale)
@cache
def splitmat(n):
    v = np.array([[comb(i,j)*2**(n-i) for j in range(n+1)] for i in range(n+1)],dtype=np.int64)
    assert v.min()>=0 and np.all(v.sum(axis=1)==2**n)
    return v, v[::-1,::-1].copy()

def split(C,axis):
    n = len(C)-1
    x = C.swapaxes(0,axis)
    if x.dtype==object and max(int(x.max()),-int(x.min()))<2**62:
        x = x.astype(np.int64)
    # Once small enough to handle in a single integer product, use both
    # dyadic splitting matrices, each with row sum 2^n before normalization.
    if max(int(x.max()),-int(x.min()))<2**(62-n):
        x = x.reshape(n+1,-1)
        return tuple((((v@x+2**n-1)>>n).reshape(C.shape)).swapaxes(0,axis) for v in splitmat(n))
    l,r = np.empty_like(x),np.empty_like(x)
    for i in range(n+1):
        l[i] = x[0]
        r[n-i] = x[-1]
        x = (x[1:]+x[:-1]+1)>>1
    return l.swapaxes(0,axis),r.swapaxes(0,axis)

def upper(j):
    return alpha(ends[j+1],ends[j+1])


def excluded(b):
    (l,L),(m,M),(n,N) = b
    if max(l,m)>N or l>M:
        return True
    # Degree 2 Bernstein form of determinant. A nonnegative coefficient
    # means this test did not prove disjointness.
    def terms(a,b):
        return [(a,a*a),((a+b)/2,a*b),(b,b*b)]
    for (x,u),(y,v),(z,w) in product(*(terms(*part) for part in b)):
        if 1+2*x*y*z>=u+v+w:
            return False
    return True

def multiplier(P,D):
    # Approximate search only. Validate final inequality with exact integer shifts.
    mask=P>0
    d=D[mask]
    if d.max()>=0: return False
    f,e=frexp(float((P[mask]/-d).max()))
    shift=min(27,62-max(int(D.max()),-int(D.min())).bit_length())
    m=ceil(f*2**shift)
    k=shift-e
    assert m>0 and D.dtype==np.int64
    assert m*max(int(D.max()),-int(D.min()))<2**62
    if abs(k)>62: return False
    if k>=0:
        return bool((P<=((-m*D)>>k)).all())
    return bool((m*D<=((-P)>>(-k))).all())

def polynomial_sign(j):
    hi = upper(j)
    C = root_tensor(j,Q(-1),hi)
    n = len(C)
    det = M(n*n,n)
    det[0,0]=1
    det[n+1,1]=2
    det[0,2]=det[2,0]=det[2*n,0]=-1
    D = up(transform(det,[(Q(-1),hi)]*3),2**48)
    count=Counter()
    def visit(P,D,b,depth=0):
        count['nodes']+=1
        if count['nodes']%100000==0: print(j,count,depth,flush=True)
        assert depth<99
        if P.max()<=0:
            count['poly']+=1
            return
        (l,L),(m,M),(r,R)=b
        if max(l,m)>R or l>M or D.max()<0:
            count['empty']+=1
            return
        if D.min()<0 and P.dtype==np.int64 and multiplier(P,D):
            count['mult']+=1
            return
        axis = depth%3
        a,c = b[axis]
        z = (a+c)/2
        for child,F,v in zip(split(P,axis),split(D,axis),[(a,z),(z,c)]):
            visit(child,F,b[:axis]+(v,)+b[axis+1:],depth+1)
    visit(C,D,((Q(-1),hi),)*3)
    print('polynomial sign',j,count,flush=True)

