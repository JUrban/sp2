"""Directed angular checks allowing gap-dependent D7 one-pair cutoffs."""
from functools import lru_cache
from flint import fmpq as Q, arb, ctx
ctx.prec = 100
pi = arb.pi()
L=Q(142,125)
T=L*(2-L)/7
H=Q(1,2)

@lru_cache(None)
def bounds(a,A):
    if A<=T:
        s=1-arb(1-7*A).sqrt()
        return s,s/arb(7).sqrt()
    if A<=H:
        s=max(L,1+15*A/16)
    else:
        s=min(Q(19,10),Q(11,4)-5*a/4)
    w2=min(s*A/(2-s),1-(2-s)*(1-A)/s)
    return arb(s),arb(w2).sqrt()

def good(a,A,b,B):
    if (A<=Q(1,16) and B<=Q(1,16)) or (A<=Q(1,16) and b>=Q(15,16)):
        return True
    sa,wa=bounds(a,A)
    sb,wb=bounds(b,B)
    c=(2-(wa+wb)**2).max(arb(1).min(2-(sa+sb)/2)).max(arb(1)/4)
    z=(arb(2+A+B)-c)/(2*arb((1+a)*(1+b)).sqrt())
    if not (z<1 and (2+a+b)*pi > 4*(1+z)):
        return False
    wedge=(2*arb((1+a)*(1+b)).sqrt()-(2+A+B)*z)/(8*(1-z*z).sqrt())
    return wedge > z.acos()/(2*pi)

def cover(a,A,b,B,depth=0):
    if a>=B:
        return 0
    if good(a,A,b,B):
        return 1
    assert depth < 22,(a,A,b,B,bounds(a,A),bounds(b,B))
    s,t=(a+A)/2,(b+B)/2
    return sum(cover(x,X,y,Y,depth+1) for x,X in ((a,s),(s,A)) for y,Y in ((b,t),(t,B)))

if __name__=="__main__":
    assert __debug__ and 15*T/16<L-1
    # Double cover transition cuts by both adjacent formulas.
    cuts=(Q(0),T,H,Q(1))
    for i in range(3):
        for j in range(i,3):
            print(i,j,cover(cuts[i],cuts[i+1],cuts[j],cuts[j+1]))
