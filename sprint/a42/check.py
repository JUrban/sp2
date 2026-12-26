"""Finite radial checks for the Laguerre packet. Run with python-flint."""
from flint import arb as A, ctx

if not __debug__:
    raise RuntimeError("Enable assertions.")
ctx.prec = 160
m = A(10**24)
q = A(".6366")
sigma = q/A(".6366197")

def cap(R,delta):
    R, delta = A(R), A(delta)
    c = 1-q/(2*R)
    x = ((1-c*c).rsqrt()-1)/2
    B = 2*((1+x)*(1+x).log()-x*x.log())
    assert 0 < c < A(".93")
    assert B+A("1e-7") < 1+R.log()+delta
    return R,delta

def imin(x):
    return x-1-x.log() if x<1 else A(0)

def main(threshold,extra):
    D=A(threshold)
    L=(1+D*D).sqrt()-D
    c=(D-1)/2
    h0=(1+L+c)/4
    k0=h0+(1+L)/4
    assert A(".56") < c < A(".57")
    assert 0 < L < A(".225")
    assert k0 < 1 and h0 < k0
    assert c*A(".45")*3<1
    assert (A(".001")/c).sqrt()/(c/4) < A(".31")
    assert (4/c).log()/2 - A(".45")*3 < A("-.35")
    caps=[cap(".337",".1003"),cap(".40",".03553"),cap(".52",".00898")]
    if extra:
        # a38/shear.md, shrunk to .6366.
        for r,d,e in [(".65",".002376",".00241"),(".75",".000328",".00036")]:
            assert A(d)-sigma.log()<A(e)
            caps.append((A(r), A(e)))
    else:
        caps.append(cap(".583",".00745"))

    assert 4*A(".15") < q
    v=1+caps[0][0].log()+caps[0][1]
    assert v < A(".013")
    assert v-A(".56")*A(".15") < A("-.01")
    for (_,delta),end in zip(caps,(A(".40"),A(".45"))):
        assert A(".56")*end < 1
        assert 1+end.log()+delta-A(".56")*end < A("-.01")

    cost=(4*c*h0).log()/2
    assert caps[-1][1]-cost < A("-2e-6")
    # Moving residual on [0,.337], and capped intervals below the last cap.
    for j in range(1,4001):
        a,b=A(j-1)/1000,A(j)/1000
        # The first cell is included for convenience.
        h,k=h0+a,k0+a
        assert (b/c).log()/2+(k/h).log()+v-A(".45")*h*h/k < A("-.03")
        for (_,delta),(end,_) in zip(caps,caps[1:]):
            # 1+log(y)-y peaks at min(1,(k0+b)*end)
            assert (b/c).log()/2-h.log()+delta-imin((k0+b)*end) < A("-.0002")
    print("D =",threshold,"  radius",caps[-1][0].str(8),
          "  final radial saving", (cost-caps[-1][1]).str(10))

if __name__=="__main__":
    assert A("0.999998").log() > A("-.000003")
    assert (1+1/A(".999998")).log() < A(".7")
    assert (10**9*m**5).log() < A("1e-7")*m
    main("2.1215",True)
    main("2.135",False)
