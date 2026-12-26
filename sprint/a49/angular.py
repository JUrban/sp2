"""Independent rational audit of the four-dimensional global certificate.

Consumes the JSON data alone.  The polynomial arithmetic is in SymPy rings.
Bernstein subdivision uses int64 lower bounds, rounding each average down.
"""
from fractions import Fraction
from itertools import product
from math import comb, factorial, lcm, prod
from pathlib import Path
import json
import numpy as np
from sympy import QQ as Q
from sympy.polys.rings import ring

if not __debug__:
    raise RuntimeError("Enable assertions")
data = json.loads((Path(__file__).parents[1]/"a08/certificate.json").read_text(),
                  parse_float=lambda x: Q(Fraction(x).numerator, Fraction(x).denominator))
B = data["B"]
A = 8+24*B
G, P, eps = (data[key] for key in ["G", "P", "eps"])
eta = Q(2,10**5)
assert B == Q(181,1000) and eps == Q(1,8000) and data["order"] == 2


def leaves(a, dep=0):
    if np.min(a) >= 0:
        return 1
    assert dep < 52
    u = np.moveaxis(a, dep % a.ndim, 0)
    left, right = np.empty_like(u), np.empty_like(u)
    for i in range(len(u)):
        left[i] = u[0]
        right[-1-i] = u[-1]
        # All entries stay below 2^62 in magnitude by convexity.
        u = (u[:-1]+u[1:])//2
    return sum(leaves(np.moveaxis(part,0,dep % a.ndim),dep+1) for part in (left,right))


def positive(name, f, start=None):
    if start is not None:
        x = f.ring.gens[0]
        f = f.compose(x,start+x*(1-start))
    degrees = f.degrees()
    den, g = f.clear_denoms()
    den = int(den)
    assert den > 0 and all(int(z)==z for z in g.values())
    a = np.zeros(tuple(n+1 for n in degrees), dtype=object)
    for i,z in g.items():
        a[i] = int(z)
    # Homogenize x^j to x^j (x+y)^(n-j), then divide by the basis normalization.
    for axis,n in enumerate(degrees):
        s = lcm(*(comb(n,i) for i in range(n+1)))
        mat = np.array([[(s//comb(n,i))*comb(n-j,i-j) if i>=j else 0
                         for j in range(n+1)] for i in range(n+1)],dtype=object)
        den *= s
        a = np.moveaxis(np.tensordot(mat,a,axes=([1],[axis])),0,axis)
    # Division by a positive integer preserves the implication from
    # nonnegativity of the rounded coefficients to that of the originals.
    bound = max(abs(a.max()),abs(a.min()),den)
    b = np.array((a*(1<<61))//bound,dtype=np.int64)
    assert np.abs(b).max() < (1<<62)
    print(name, degrees, leaves(b),flush=True)


def evaluate(pol, t):
    return sum(x*t**i for i,x in enumerate(pol))


def arctan(k):
    t = [Q((-1)**i,(2*i+1)*k**(2*i+1)) for i in range(20)]
    return sum(t),sum(t[:-1])


def beta(i,j):
    """Integral of v^(2i) (1-v^2)^j from 0 to 1 by parts."""
    return Q(2**j*factorial(j),prod(2*i+2*l+1 for l in range(j+1)))


def angle():
    lo, hi = arctan(5)
    a,b = arctan(239)
    lo,hi = 16*lo-4*b,16*hi-4*a
    assert A < (1-eta)*2*lo**2
    y0 = Q(57735,10**5)
    assert 0 < 3*y0**2 < 1

    # Integrate the series for twice z^4/(1+q z^2)^3, using 20 terms.
    _, y = ring("y",Q)
    N = 20
    # Coefficients in x = q z^2. First integrate out the z powers.
    f = Q(16,27)*sum(Q(comb(i+2,2),3**i)*(1-2*y)**i for i in range(N))
    J = sum(c*y**(2*i)/(2*i+5) for (i,),c in f.items())
    err = Q(32*comb(N+2,2),5*27*3**N)
    assert 3*(N+1)>2*(N+3)
    positive("series lower", J-err,y0)
    pd = evaluate(P,3*y**2-2).diff(y)//(2*y)
    assert pd*2*y == evaluate(P,3*y**2-2).diff(y)
    for label,sign,p,h in (("lower",1,hi,lo),("upper",-1,lo,hi)):
        value = (6*A*(J-sign*err)/p**2 - pd)*y**5 - Q(9,2)*B/h
        positive("derivative "+label,eps*y**5+sign*value,y0)

    b5 = [Q(c,10**9) for c in [1996757371,-5881424652,10477724564,-12098329221,
                                7966171489,-2213187893]]
    w5 = [Q(c,10**9) for c in [10**9,-1121348973,1083754507,-918558174,550106300,-154694820]]
    h = Q(414214,10**6)
    assert (1+h)**2 > 2
    positive("integral envelope",2-(1+y)**3*evaluate(b5,y))
    positive("weight envelope",1-(1+h*y)*(1+h*h*y)**3*evaluate(w5,h*y*(2+h*y)))
    _, y,z = ring("y,z",Q)
    q = y*y
    s = q*(1-z*z)
    F = evaluate([evaluate(row,3*q-2) for row in G],s)
    positive("radial polynomial", F-eta,y0)
    # Expand z^2(1-z^2) B5(q z^2 + a s(1-z^2)), integrate a and z.
    j = sum(v*comb(n,k)*q**k*s**(n-k)*beta(k+1,n-k+1)/(n-k+1)
            for n,v in enumerate(b5) for k in range(n+1))
    for p in (lo,hi):
        f = (6*A*j-p**2*F)*s*(y*z)**3 + 3*B*p*((1-s)**3*evaluate(w5,s)-z**3)
        f1,rem = divmod(f,1-z)
        assert not rem
        positive("radial shift", f1,y0)


def flags():
    R,s,m,t,r = ring("s,m,t,r",Q)
    b,c,d = (4+2*m)/3,(3+t)/2,2-2*r/5
    def average(pol):
        # Integrate by parts in both independent variables u^2 and v.
        return sum(a*comb(n-i,j)*beta(n-i-j,j)/(n+1)
                   *(3*b-5)**i*(3*c-5)**j*(3*d-5)**(n-i-j)
                   for n,a in enumerate(pol) if a for i in range(n+1) for j in range(n+1-i))
    score = evaluate([average(row) for row in [P]+G],s)
    score -= score.get((0,0,0,0),0)+eps*(m/3+t/6+r/15)
    score -= eta*(s+m+t+r)
    positive("short flags",score.evaluate([(s,0),(t,1),(r,0)]))
    terms,slacks = [],[]
    for j,x,y,w,kappa,p in [(2,b,1+s,s,m,Q(708,1000)),(3,c,b,s+m,t,Q(578,1000)),
                             (4,d,c,s+m+t,1-r,Q(1,2))]:
        assert 1 <= j*p*p and 0<p<1
        a = 2-x
        u = 1-j*(x-y+a*p)/2
        base = 4*x-4-x*y
        L = 2-(j-1)*a-j*(1+u+u*u)*base/2
        terms.append(L*w-(j-1)*a*kappa)
        slacks.append(base*{2:Q(3,2),3:3,4:5}[j])
    assert L.evaluate(r,0) == 2*L.evaluate(r,0).ring.gens[2]**3
    assert slacks == [3*m-(2+m)*s,4*t-(3+t)*m,5*(1-r)-(5-r)*t]
    dims = data["shape"]
    assert len(dims)==6 and all(ds[:i]==[0]*i for i,ds in enumerate(dims[:3],1))
    coef = iter(data["multipliers"])
    for f, ds in zip(terms+slacks,dims):
        assert len(ds)==4 and min(ds)>=0
        basis = [[comb(n,i)*v**i*(1-v)**(n-i) for i in range(n+1)] for n,v in zip(ds,R.gens)]
        weight = R.zero
        for row in product(*basis):
            a = next(coef)
            assert a >= 0
            weight += a*prod(row)
        score -= weight*f
    assert next(coef,None) is None
    positive("global", score)

if __name__=="__main__":
    angle()
    flags()
    print("B",B,"eta",eta)
