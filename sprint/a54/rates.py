"""Explicit fixed-angle consequences of a27/sine.md, rigorous Arb endpoints."""
from flint import arb as a, ctx

if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec = 160


def upper(n, packing):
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


if __name__ == "__main__":
    for N, code, density in [
        (10**7, ".401272833", "-.599120809"),
        (2*10**7, ".401230494", "-.599165860"),
        (5*10**7, ".401197613", "-.599200795"),
        (10**8, ".401183156", "-.599216125"),
        (10**9, ".401163728", "-.599236649"),
        (10**10, ".401159437", "-.599241138"),
    ]:
        x, y = upper(N, False), upper(N, True)
        assert x < a(code) and y < a(density)
        print(N, x.str(20), y.str(20))
