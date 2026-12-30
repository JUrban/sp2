"""Independent coefficient recurrence and real-root count using SymPy."""

from math import factorial
from pathlib import Path
import sys
import sympy as sp

x, z = sp.symbols("x z")
R = sp.Rational(3141592653589793, 10**15)


def check(path):
    data = Path(path).read_text().splitlines()
    d = int(data[0])
    n = 16 - d
    a = sp.Matrix([list(map(int, l.split())) for l in data[1:]])
    D = a.cols - 1
    # q_i = 2^i i! L_i^{(d/2-1)}(x).
    q = [sp.Poly(1, x), sp.Poly(d - 2 * x, x)]
    for i in range(1, D):
        q.append(q[-1] * sp.Poly(4 * i + d - 2 * x, x) - 2 * i * (2 * i + d - 2) * q[-2])
    polys = [f * 2 ** (D - i) * (factorial(D) // factorial(i)) for i, f in enumerate(q)]

    def linear(comb):
        return sum((p * c for p, c in zip(polys, comb)), sp.Poly(0, x))

    def positive(f, cut):
        assert f.eval(cut) > 0 and f.LC() > 0
        assert f.count_roots(cut, sp.oo) == 0

    f0 = linear(a.row(0)).eval(0)
    for k in range(a.rows):
        positive(-linear(a.row(k)), R * max(0, 4 - k))
    for j in range(n + 1):
        H = sp.Poly((1 - z) ** j * (1 + z) ** (n - j), z)
        v = sp.Matrix([[H.nth(k) for k in range(a.rows)]]) * a
        p = linear([val * (-1) ** i for i, val in enumerate(v)])
        positive(p, 0)
        if j == 0:
            den = p.eval(0)
    assert f0 > 0 and den > 0
    ratio = (32 * f0) ** 2 / (den**2 * 2**d)
    print("Dimension", d, "rows", a.rows, "degree", D, "root-free polynomials", a.rows + n + 1)
    print("Squared ratio", ratio)


if __name__ == "__main__":
    assert __debug__
    for f in sys.argv[1:] or sorted(Path(".").glob("d?.txt")) + ["plane.txt"]:
        check(f)
