"""Directed angular checks when only integral-shift pairs can be near one."""
from flint import fmpq as Q, arb, ctx

ctx.prec = 100
pi = arb.pi()

def cover(x,y,X,Y,c,depth=0):
    # Squared lengths range over [x,X], [y,Y], and at least c.
    z=arb(X+Y-c)/(2*arb(x*y).sqrt())
    if (x+y)*pi>4*(1+z) and z<1:
        W=(2*arb(x*y).sqrt()-(X+Y)*z)/(8*(1-z*z).sqrt())
        if W>z.acos()/(2*pi):
            return 1
    assert depth<14
    u,v=(x+X)/2,(y+Y)/2
    return sum(cover(i,j,I,J,c,depth+1) for i,I in ((x,u),(u,X)) for j,J in ((y,v),(v,Y)))

if __name__=="__main__":
    assert __debug__
    for l,r,c in [(5,5,2),(4,7,5),(4,5,7)]:
        print(l,r,c,cover(Q(l,4),Q(r,4),Q(2),Q(2),Q(c,4)))
