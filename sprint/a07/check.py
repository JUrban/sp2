"""Directed angular checks for the one-edge-per-triple theorem."""
from functools import lru_cache
from flint import fmpq as Q, arb, ctx

ctx.prec = 96
pi = arb.pi()
@lru_cache(None)
def norm(a):
    x=arb(a)
    if 64*a<9:
        return (1-(1-7*x).sqrt()) / arb(7).sqrt()
    return (9*x/7).sqrt()

def good(a,b,A,B):
    if min(A,B)>Q(1,8) and max(A,B)-min(a,b)>Q(7,8):
        return False
    # a<=x<=A, b<=y<=B. Either coordinate may have the smaller value.
    c=(2-(norm(A)+norm(B))**2).max(arb(1) if min(A,B)<=Q(1,8) else arb(7)/8)
    z=(arb(2+A+B)-c)/(2*arb((1+A)*(1+B)).sqrt())
    if not ((2+a+b)*pi > 4*(1+z)):
        return False
    wedge=(2*arb((1+a)*(1+b)).sqrt()-(2+A+B)*z)/(8*(1-z*z).sqrt())
    return wedge > z.acos()/(2*pi)

def cover(a,b,d,depth=0):
    if a>b:
        return 0
    A,B=a+d,b+d
    if B<=Q(1,16) or (A<=Q(1,16) and b>=Q(15,16)):
        return 1
    if good(a,b,A,B):
        return 1
    assert depth < 17,(a,b,A,B)
    r=d/2
    return sum(cover(x,y,r,depth+1) for x in (a,a+r) for y in (b,b+r))

if __name__=="__main__":
    assert __debug__
    print("Verified boxes",cover(Q(0),Q(0),Q(1)))
