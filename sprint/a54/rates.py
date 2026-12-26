"""Explicit fixed-angle consequences of a27/sine.md, rigorous Arb endpoints."""
from flint import arb as a, ctx

if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec = 160


def upper(n,packing):
    g = a(".062161343") if packing else 1/a(3).sqrt()-a(".5")
    assert a(".060") < g < a(".078")
    entropy = (1+g)*(1+g).log()-g*g.log()
    S = 4*g*(1+g)/(1+2*g)**2
    s = S.sqrt()
    n = a(n)
    assert s > a(".45") and S > a(".2") and s*S*667 > 60
    mu = g*g/9
    d = a("1.10")
    j = S/(2-S)+a(".67")*(20*n.log()/n).sqrt()
    gain = (mu-8/n)*(j*S.log()+((2-S)/d).log())
    assert gain>0 and mu>8/n
    r = n**(a(2)/3)
    loss = (a("1.30")/r+1/n)*(1+1/g).log()+(667*r).log()/n
    value = entropy-gain+loss
    if packing:
        assert s<a(".5")
        value += ((1-s)/2).log()/2
    return value/a(2).log()


if __name__=="__main__":
    for N in [10**7,2*10**7,5*10**7,10**8,10**9,10**10]:
        print(N,*(upper(N,p).str(20) for p in (False,True)))
