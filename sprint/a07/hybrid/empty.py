"""Half-grid hybrid bound when integral shifts are sufficiently far."""
from flint import fmpq as Q, arb, ctx

ctx.prec=96
N=256
D=arb(Q(59,100))
pi=arb.pi()
s0=arb(Q(1,4))
ds=(D*D-s0)/N
H=[Q(i,4) for i in range(1,6)]
def conflict_sq(h,g):
    c=max(Q(5,2)-h-g,h+g-2)
    if c<=Q(5,4):
        return c

def separation_sq(h,g):
    return min(max(Q(5,2)-h-g,h+g-2),1 if h==g else 2)

def gap(x,y,c):
    return ((x*x+y*y-c)/(2*x*y)).acos()

def upper(d,h,g):
    c=conflict_sq(h,g)
    if c is None or max(h,g,c)>4*d*d:
        return arb(0)
    assert max(h,g,c)<4*d*d
    def at_left(a,b):
        x=arb(a).sqrt()
        y=arb(b).sqrt()
        if c>b:
            xstar=(d*(c-b)/(arb(c).sqrt()-d)).sqrt()
            x=x.max(xstar)
        return (x/(2*d)).acos()+(y/(2*d)).acos()-gap(x,y,arb(c))
    return at_left(h,g).max(at_left(g,h)).max(0)

def charge(h):
    return arb(Q(249 if h<=1 else 170,1000))

def main():
    for h in H:
        for g in H:
            c=arb(separation_sq(h,g))
            for x in [arb(h).sqrt(),2*D]:
                for y in [arb(g).sqrt(),2*D]:
                    assert x*x+y*y-c<2*x*y*(charge(h)+charge(g)).cos()
    W=V=arb(0)
    for k in range(1,N+1):
        d=(s0+k*ds).sqrt()
        w=v=arb(0)
        for h in H[:-1]:
            for g in H[:-1]:
                if h<=g:
                    w=w.max(upper(d,h,g)/2)
        for h in H[:-1]:
            v=v.max(upper(d,h,H[-1])-w)
        v=v.max(upper(d,H[-1],H[-1])/2)
        W+=w*ds
        V+=v*ds
    coef=(D*D-1/pi)
    print("Charges", W/coef,V/coef)
    assert W<arb(Q(239,1000))*coef
    assert V<arb(Q(147,1000))*coef
    print("Certified",D)
if __name__=="__main__":
    assert __debug__
    main()
