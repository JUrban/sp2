"""Rational scalar check of the mixed Hadamard penalty."""
from fractions import Fraction as F
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from check_line14 import psi, ROWS


def check_row(c100, tail):
    C = F(c100, 100)
    knots = [F(k, 20) for k in range(21)]
    val = [F(x, 10000) for x in [25*k*k for k in range(13)] + tail]
    assert all(v >= t*t for v,t in zip(val,knots))
    assert val[-2:] == knots[-2:]
    for j in range(700, 950):
        a,b = F(j,1000), F(j+1,1000)
        G = 4*(1-a)**2
        Q = 5-G
        if Q*psi(b) > C*b*b:
            continue
        lower,upper = G/Q, F(100)
        k = int(20*b)
        end = val[k]+(20*b-k)*(val[k+1]-val[k])
        for t,f in list(zip(knots[:k+1],val[:k+1]))+[(b,end)]:
            r = t*t-Q*psi(t)/C
            s = f-t*t-G*psi(t)/C
            if r > 0:
                upper = min(upper,s/r)
            elif r < 0:
                lower = max(lower,s/r)
            else:
                assert s >= 0
        assert lower <= upper
    print("Mixed scalar verified for C",C)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are active")
    for c,_,tail in ROWS:
        check_row(c,tail)
