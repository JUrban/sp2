"""Independent, rational and integer-only checks of the a09 strong BV3 caps."""
import json
from math import comb, factorial, prod
from pathlib import Path
import sys

from flint import fmpq as Q, fmpq_mat as Matrix, fmpq_mpoly_ctx, fmpq_poly as Polynomial
import numpy as np


CERTS = Path(__file__).resolve().parents[2]/'a09'/'strong'/'certificates'
ctx = fmpq_mpoly_ctx.get(('u','v','t'))
u,v,t = ctx.gens()
one = ctx.constant(1)
X = Polynomial([0,1])


def hexexact(s):
    """Read hex significand times a power of two, without binary64 arithmetic."""
    significand, exponent = s.split('p')
    a,b = significand.split('.')
    return Q(int(a+b,16))*Q(2)**(int(exponent)-4*len(b))


def entry(pair):
    assert len(pair) == 2
    return sum(map(hexexact,pair))


def gegen(n,j,x,rad2=1):
    """Homogenized C_j for parameter (n-2)/2. rad2 is the square of the radius."""
    return sum(Q((-1)**h*prod(range(n-2,n-2+2*(j-h),2)),
                 2**h*factorial(h)*factorial(j-2*h))*x**(j-2*h)*rad2**h
               for h in range(j//2+1))


def positive_definite(rows):
    assert all(len(r) == len(rows) for r in rows)
    assert all(rows[i][j] == rows[j][i] for i in range(len(rows)) for j in range(i))
    assert all(Matrix([r[:m] for r in rows[:m]]).det()>0 for m in range(1,len(rows)+1))


def build(w):
    n,d = w['dim'],w['d_bv']
    assert type(n) is int and n>=4 and type(d) is int and d>=2
    c = hexexact(w['s0_hex'])
    a = [entry(z) for z in w['a']]
    assert 0<len(a)<=2*d and min(a)>=0
    b,e,f = [entry(w['b'][k]) for k in ('b00','b01','b11')]
    positive_definite([[b,e],[e,f]])
    assert len(w['G'])==d+1
    W = 0*one
    for k,g in enumerate(w['G']):
        m = d+1-k
        assert g['k']==k and g['order']==m and len(g['entries'])==m
        rows = [list(map(entry,r)) for r in g['entries']]
        positive_definite(rows)
        A = [gegen(n+2*k,j,u) for j in range(m)]
        B = [gegen(n+2*k,j,v) for j in range(m)]
        factor = gegen(n-1,k,t-u*v,(1-u**2)*(1-v**2))/comb(n+k-4,k)
        W += factor*sum(A[i]*B[j]*rows[i][j] for i in range(m) for j in range(m))
    tri = (W+W.compose(u,t,v)+W.compose(v,t,u))/3+f
    assert tri == tri.compose(v,u,t) == tri.compose(t,v,u)
    obj = 1+b+sum(a)+W(1,1,1)
    # Three choices of the repeated entry, evaluated on the trivariate polynomial.
    collapsed = W.compose(u,u,one)+W.compose(one,u,u)+W.compose(u,one,u)
    pair = sum(X**j*coef for (j,h,l),coef in collapsed.to_dict().items() if h==l==0)
    assert collapsed.degrees()[1:]==(0,0)
    pair += 1+2*e+f+sum(ak*gegen(n,j,X)/comb(n+j-3,j) for j,ak in enumerate(a,1))
    return c, obj, pair, tri


def strictly_positive(p,low,high):
    assert low < high and p(low)>0 and p(high)>0
    chain = [p,p.derivative()]
    while chain[-1]:
        rem = -(chain[-2]%chain[-1])
        chain.append(rem/abs(rem.leading_coefficient()) if rem else rem)
    def changes(x):
        signs = [s>0 for h in chain if (s:=h(x))]
        return sum(a!=b for a,b in zip(signs,signs[1:]))
    assert changes(low) == changes(high)


def corner(pair,x,y):
    # pair(x)+2*pair(sqrt(y)) = a+b*sqrt(y).
    a = pair(x)+2*sum(pair[j]*y**(j//2) for j in range(0,len(pair),2))
    b = 2*sum(pair[j]*y**(j//2) for j in range(1,len(pair),2))
    assert y>0
    if b>=0:
        assert a<0 and a*a>b*b*y
    else:
        assert a<0 or a*a<b*b*y


def cyclic(c,pair):
    T = 1/(2*(1-c))
    assert 1<T<=Q(21,20)
    strictly_positive(-pair,Q(-1),Q(1,2))
    dp = pair.derivative()
    strictly_positive(dp,1-T/2,c)
    strictly_positive(dp.derivative()-4*dp,1-T/2,c)
    corner(pair,1-T/2,T/4)
    corner(pair,c,1/(4*T))
    return T


def bernstein(F,d,c):
    """Exact power-to-Bernstein transform on [-1,c]^3 via polar forms."""
    M = np.empty((d+1,d+1),dtype=object)
    for i in range(d+1):
        p = (1-X)**(d-i)*(1+X*c)**i
        M[i,:] = [p[j]/comb(d,j) for j in range(d+1)]
    A = np.full((d+1,)*3,Q(0),dtype=object)
    for ijk,coef in F.to_dict().items():
        A[ijk] = coef
    for _ in range(3):
        A = np.tensordot(A,M,axes=([0],[1]))
    return A


def integer_upper(A):
    scale = (2**60)//(1+max(int(abs(x).ceil()) for x in A.flat))
    assert scale>=2**30
    B = np.array([int((x*scale).ceil()) for x in A.flat],dtype=np.int64)
    assert abs(B).max()<=2**60
    return B.reshape(A.shape)


def bisect(A,axis):
    b = np.moveaxis(A,axis+1,0)
    left,right = np.empty_like(b),np.empty_like(b)
    for j in range(len(b)):
        left[j] = b[0]
        right[-1-j] = b[-1]
        b = (b[1:]+b[:-1]+1)//2
    return np.moveaxis(left,0,axis+1),np.moveaxis(right,0,axis+1)


def separated(f,g):
    # Is there a nonnegative rational lambda with f+lambda*g<=0 coefficientwise?
    pos = f>0
    if (g[pos]>=0).any():
        return False
    a,b = 0,1
    for x,y in zip(f[pos].tolist(),g[pos].tolist()):
        if x*b > -y*a:
            a,b = x,-y
    # Products are arbitrary-precision Python integers.
    pos = g>0
    return all(x*b+y*a<=0 for x,y in zip(f[pos].tolist(),g[pos].tolist()))


def triples(poly,d,c):
    gram = 1+2*u*v*t-u*u-v*v-t*t
    F,G = [integer_upper(bernstein(h,d,c)) for h in (poly,gram)]
    stack = [(np.stack([F,G]),(0,)*3,(2**64,)*3,0)]
    hist = dict(nonpositive=0,infeasible=0,multiplier=0,order=0)
    deepest = 0
    while stack:
        A,lo,hi,depth = stack.pop()
        deepest = max(depth,deepest)
        if any(lo[i]>hi[j] for i in range(3) for j in range(i+1,3)):
            hist['order']+=1
        elif A[0].max()<=0:
            hist['nonpositive']+=1
        elif A[1].max()<0:
            hist['infeasible']+=1
        elif separated(*A):
            hist['multiplier']+=1
        else:
            assert depth<192, (lo,hi,A[0].max(),A[1].max())
            i = depth%3
            a,b = bisect(A,i)
            mid = ((lo[i]+hi[i])//2,)
            stack.append((a,lo,hi[:i]+mid+hi[i+1:],depth+1))
            stack.append((b,lo[:i]+mid+lo[i+1:],hi,depth+1))
    return hist,deepest


def check(n,w=None):
    if w is None:
        w = json.loads((CERTS/f'd{n}.json').read_text())
    assert w['n']==n and w['caps']
    bounds = []
    for z in w['caps']:
        d = z['d_bv']
        assert z['dim']==n
        c, obj, pair, tri = build(z)
        T = cyclic(c,pair)
        M = Q((10**6*obj).ceil(),10**6)
        assert 0<obj<=M
        print(n,d,'PSD and cyclic pairs PASS','T',T,'M',M,flush=True)
        hist,depth = triples(tri,d,c)
        print(n,d,'triples PASS',hist,'maximum depth',depth,flush=True)
        bounds.append((T,M))
    return sorted(bounds)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    dims = list(map(int,sys.argv[1:])) or sorted(int(p.stem[1:]) for p in CERTS.glob('d*.json'))
    assert dims
    for n in dims:
        check(n)
    print("PASS independent BV3 checks",dims)
