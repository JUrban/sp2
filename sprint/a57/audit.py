"""Recheck a50's finite cases from integer weights with the factored Casimir formulas."""
from pathlib import Path
import sys
from math import isqrt
from fractions import Fraction
from functools import lru_cache

from flint import arb as R, ctx
if not __debug__:
    raise RuntimeError("Enable assertions")
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'a50'))
import bridge

def edge(n,u,k,l):
    h = [n+2*t-2*(r+1) for r,t in enumerate(u)]
    g = n+2*k-3
    x = h[l]
    y = h[1-l]
    rho = n-4
    a = (x+rho)*(x+2-rho)*((x+1)**2-g**2)**2
    b = 4*x*(x+2)*(x*x-y*y)*((x+2)**2-y*y)
    assert a>0 and b>0
    return isqrt((a<<180)//b)

@lru_cache(maxsize=2048)
def harmonic(n,k):
    return R.bin_uiui(n+k-1,k)-(R.bin_uiui(n+k-3,k-2) if k>=2 else 0)

def bound(n,k,v):
    assert type(k)==int and type(n)==int and n>1000
    assert all(type(a)==type(b)==type(t)==int and a>=k>=b>=0 and t>0
               for (a,b),t in v.items())
    Jv={u:0 for u in v}
    norm=sum(a*a for a in v.values())
    cost=R(0)
    for (a,b),r in v.items():
        correction=1-R(b)*(b+n-4)/(a+1)/(a+n-3)
        cost+=r*(harmonic(n,a)*harmonic(n-2,b)*correction).sqrt()
        for l,u in enumerate([(a+1,b),(a,b+1)]):
            if u in v:
                w=edge(n,(a,b),k,l)
                Jv[a,b]+=w*v[u]
                Jv[u]+=w*r
    S=min(Fraction(Jv[u],z) for u,z in v.items())
    s=R(S.numerator)/S.denominator/2**90
    lam=R(sum(Jv[u]*z for u,z in v.items()))/norm/2**90
    assert 0<s<lam<1
    P=cost**2/(norm*harmonic(n-1,k))
    r=R(n)/2
    t=r*(lam-s)/(1-s)
    b2=R.pi()/4*n/(n+1)
    rho=(1+t+((1-t)**2+4*t*b2).sqrt())/2-(r+1)*s**r
    assert rho>0
    return (P*(r+1)/rho).log()+r*((1-s)/2).log()+n*R(3)*R(2).log()/5

def test(n,k=563,shift=1.9):
    ctx.prec=160
    rows=list(bridge.graph_rows())
    pts=[(i,j) for j,a,b in rows for i in range(a,b+1)]
    weights=bridge.propose(n,*bridge.setup(n,k,rows),shift)
    score=bound(n,k,{u:t for u,t in zip(pts,weights) if t})
    return score

if __name__=="__main__":
    scores=[((test(n)+R("0.0018")*(n-27936)).upper(),n) for n in range(27936,28050)]
    print(len(scores),max(scores))
    assert max(scores)[0]<R('-0.0004')
