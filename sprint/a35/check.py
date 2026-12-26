"""Directed check of the integer trial vector on three-row graphs.

Run from the repository root with venv/bin/python sprint/a35/check.py
after building the optional numerical helper as described in README.md.
"""
from functools import lru_cache
from math import isqrt
from pathlib import Path
import json
import sys
from flint import arb as A, ctx
if not __debug__:
    raise RuntimeError("Enable assertions")

def edge(n, x, y, z, k, m):
    """Floor of the edge to x+2, multiplied by 2^72. x,y,z doubled shifted lengths."""
    r = n-6
    h = (x+1)**2
    P = (h-(2*k+n-3)**2)*(h-(2*m+n-5)**2)
    U = (x+r)*(x+2-r)*P*P
    V = 4*x*(x+2)
    for t in (y,z):
        V *= (x*x-t*t)*((x+2)**2-t*t)
    assert U > 0 and V > 0
    return isqrt((U << 144)//V)

def dimensions(n,k,m,v):
    @lru_cache(None)
    def harmonic(N,t):
        return A.bin_uiui(N+t-3,t)*(2*t+N-2)/(N-2)

    @lru_cache(None)
    def last(j,h):
        return (harmonic(n-2,j)*harmonic(n-4,h)
                *((j-h+1)*(j+h+n-5))/((j+1)*(j+n-5)))

    root = A(0)
    for (i,j,h),a in v.items():
        assert all(type(u) is int for u in (i,j,h,a))
        assert i >= k >= j >= m >= h >= 0 and a > 0
        num = (i-j+1)*(i+j+n-3)*(i-h+2)*(i+h+n-4)
        den = (i+1)*(i+n-3)*(i+2)*(i+n-4)
        D = harmonic(n,i)*last(j,h)*num/den
        root += a*D.sqrt()

    rank = (harmonic(n-1,k)*harmonic(n-3,m)
            *((k-m+1)*(k+m+n-4))/((k+1)*(k+n-4)))
    return root,rank

def components(n,k,m,v):
    """v maps distinct (i,j,h) tuples to positive integers."""
    ctx.prec = 150
    assert all(type(u) is int for u in (n,k,m))
    assert n >= 8 and k >= m >= 0 and type(v) is dict and v
    root,rank = dimensions(n,k,m,v)
    total = norm = 0
    for (i,j,h),a in v.items():
        assert all(type(u) is int for u in (i,j,h,a))
        assert i >= k >= j >= m >= h >= 0 and a > 0
        norm += a*a
        x,y,z = 2*i+n-2,2*j+n-4,2*h+n-6
        for b,p,q,r in [(v.get((i+1,j,h)),x,y,z),
                        (v.get((i,j+1,h)),y,x,z),
                        (v.get((i,j,h+1)),z,x,y)]:
            if b is not None:
                total += 2*edge(n,p,q,r,k,m)*a*b
    return root,rank,total,norm

def certify(n,k,m,v):
    root,rank,total,norm = components(n,k,m,v)
    # u/w is a lower bound for the Rayleigh quotient. p/q is s.
    u,w = total,norm<<72
    p,q = (n+2)*u-2*w,n*w
    assert rank>0 and root>0 and 0<p<q
    inner = A(max(0,2*p-q))/q
    projection = (A(q-p)/(2*q))**(A(n)/2)/(1-inner**n)
    bound = (n+2)*root**2*projection/(2*norm*rank)
    assert bound>0
    return bound, A(p)/q

def propose(args):
    """No numerical assertion made here. Integer validation follows."""
    from fast import trial
    _,data = trial(*args)
    weights = (data['z']*(2.**45/max(data['z']))).round().astype('int64').tolist()
    return {tuple(c):a for c,a in zip(data['coords'].T.tolist(),weights) if a>0}

def replay(records,*,load=None):
    for rec in records:
        args = rec['args']
        n,k,m = args[:3]
        v = propose(args) if load is None else load(rec)
        bound,s = certify(n,k,m,v)
        print(n,k,m,len(v),s.str(11),bound.str(12),flush=True)
        assert bound < A(rec['upper'])
    print("verified",len(records))

if __name__=="__main__":
    data = json.loads(Path(__file__).with_name('witnesses.json').read_text())
    replay([rec for rec in data if not sys.argv[1:] or str(rec['args'][0]) in sys.argv[1:]])
