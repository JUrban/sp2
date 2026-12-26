"""Read only literal data from the audited directory. Decimal inputs are exact."""
import ast
import sys
from fractions import Fraction as Q
from pathlib import Path
from flint import arb as A, acb as C, fmpq, ctx

if not __debug__:
    raise RuntimeError("Enable assertions")
secant = "--secant" in sys.argv[1:]
ctx.prec = 128
ctx.threads = 1
folder = Path(__file__).resolve().parents[2] / "a37" / "ratio"


def literal(script, var):
    source = folder / "secant" if secant and script=="data.py" else folder
    for node in ast.parse((source / script).read_bytes()).body:
        if isinstance(node, ast.Assign) and getattr(node.targets[0], 'id', '') == var:
            return ast.literal_eval(node.value)
    raise ValueError(var)


def ball(q):
    return A(fmpq(q.numerator, q.denominator))


D = Q(literal("data.py", "D"))
assert D == Q("2.031" if secant else "2.0315")
d = Q("1.999999")
m = 10**12
N = d*m
c = (D-1)/2
p = Q(".49995" if secant else ".4995")
half = Q(1,2)
lines = [tuple(map(Q, row)) for row in literal("data.py", "lines")]
raw = [tuple(map(Q, row)) for row in literal("data.py", "factors")]
assert (len(raw),len(lines)) == ((222,31) if secant else (218,20))


def slope(a,b):
    return (1-2*a)/((half-a)**2+b*b)


a, b, _ = raw[0]
raw[0] = a,b,-sum(slope(u,v)*w for u,v,w in raw[1:])/slope(a,b)
assert sum(slope(u,v)*w for u,v,w in raw) == 0
slope_bound = 100000 if secant else 5000
assert sum(abs(slope(u,v)) for u,v,w in raw) < slope_bound
assert all(0<u<3 and 0<=v<5 and (w>0 or w+1/N<0) for u,v,w in raw)
assert [u for u,v,w in raw if v==0] == [p]
assert all(u<p for u,v,w in raw if w<0 and v>0)
assert all((u-p)**2 < 323*v*v for u,v,w in raw if v)
assert 1/N < Q("5.02e-13")
rounding = A(0).union(ball(1/N))
items = [(ball(a),ball(b),ball(w)+rounding) for a,b,w in raw]
roots = [(C(a,b),v) for a,b,v in items if b>0]
assert len(roots) == len(raw)-1 and all(v>0 or v<0 for z,v in roots)
alpha, = [-v for a,b,v in items if b==0]
total = sum(v for a,b,v in items)
if secant:
    assert A(".79") < 2*total < A(".81") and alpha > A(".000004")
else:
    assert A(".07") < 2*total < A(".09") and alpha > A(".000024")
if __name__ == "__main__":
    print("first coefficient", ball(raw[0][-1]).str(22))
    print("twice sum of rounded weights", (2*total).str(14))
    print("positive, negative, real pole", sum(v>0 for _,v in roots),
          sum(v<0 for _,v in roots), alpha.str(14))
