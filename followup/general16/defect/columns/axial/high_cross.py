"""Second radial calculation by direct interval evaluation over squared distances."""

import sys
from pathlib import Path
from flint import arb as A, ctx

sys.path.insert(0, str(Path(__file__).resolve().parents[4] / "solo16/annulus/wide"))
from ends import area

ctx.prec = 128


def check(l, h, depth=0):
    s = A(l).union(A(h)) / 1024
    w = A("13.1") * area(s, "3.8") + A(".55") * area(s, "4.65")
    r = s.sqrt()
    if w * r**7 * r.sqrt() * (A("5.44") * r).exp() > 2500000:
        return 1
    assert h > l + 1, (l, h, w)
    m = (l + h) // 2
    return check(l, m, depth + 1) + check(m, h, depth + 1)


if __name__ == "__main__":
    assert __debug__
    assert 25 * 29860 >= 729 * 1024
    print("Both radial coefficients on", check(16 * 1024, 29860), "squared distance intervals")
    assert A("13.65") + 41 * ((A(121) / 72 - A("5.44")) * A("1.4")).exp() < 14
    print("Tail passed")
