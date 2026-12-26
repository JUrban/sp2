"""Tail polynomial of a D5 triple and one-sided Bernstein arithmetic."""
from core import *
import numpy as np
from itertools import product

scale = 2**52

def root_tensor(j,lo,hi):
    # Rows flatten (first,second) argument. Fraction arithmetic up to
    # the conversion to fixed point including the permutation average.
    n = len(B[j])-1
    N = n+1
    coeffs = M(N*N,N)
    for layer in B[j:]:
        for l,m in enumerate(layer):
            f = harmonic(4,l)
            for p in range(l//2+1):
                s = l-2*p
                for a in range(s+1):
                    proj = (1-X**2)**p*X**a
                    v = tensor([proj*L[i] for i in range(len(layer)-l)],lo,hi,n)
                    slab = v*m*v.transpose()
                    c = f[s]*comb(s,a)*(-1)**a
                    for i,x in enumerate(slab.entries()):
                        coeffs[i,s-a] += c*x
    val = coeffs*tensor([X**k for k in range(N)],lo,hi,n).transpose()
    def entry(a,b,c):
        assert val[N*a+b,c]==val[N*b+a,c]
        u = (val[N*a+b,c]+val[N*a+c,b]+val[N*b+c,a])/3
        return int((u*scale).ceil())
    out = [entry(*idx) for idx in product(range(N),repeat=3)]
    print('root tensor',j,lo,hi,'degree',n,'range',min(out)/scale,max(out)/scale,flush=True)
    assert max(map(abs,out))<2**62
    return np.array(out,dtype=np.int64).reshape((N,N,N))

@cache
def splitmat(n):
    v = np.array([[comb(i,j)*2**(n-i) for j in range(n+1)] for i in range(n+1)],dtype=np.int64)
    assert v.min()>=0 and np.all(v.sum(axis=1)==2**n)
    return v, v[::-1,::-1].copy()

def split(C,axis):
    n = len(C)-1
    x = C.swapaxes(0,axis)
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

if __name__=='__main__':
    for j in range(3):
        root_tensor(j,Q(-1),upper(j))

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

def polynomial_sign(j):
    hi = upper(j)
    C = root_tensor(j,Q(-1),hi)
    total = 0
    worst = -2**62
    def visit(P,b,depth=0):
        nonlocal total,worst
        total += 1
        if total%100000==0:
            print(total,worst,depth,b,flush=True)
        assert depth<99,(P.max(),b)
        if excluded(b): return
        val = int(P.max())
        if val<=0:
            worst=max(worst,val)
            return
        axis = depth%3
        a,c = b[axis]
        z = (a+c)/2
        for child,v in zip(split(P,axis),[(a,z),(z,c)]):
            visit(child,b[:axis]+(v,)+b[axis+1:],depth+1)
    visit(C,((Q(-1),hi),)*3)
    print('polynomial sign',j,total,'upper',Q(worst,scale),flush=True)
