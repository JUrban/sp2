"""A signed bound tangent to the shared-neighbor excess. Polynomial method."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from direct import extract, F, x, y, u, P, Q, show, segment


def check():
    A, m = extract(Path(__file__).with_name("data.json"))
    assert m == 3
    g = lambda t: (1 + t / 2) ** 3
    V = lambda t: 1 - Q(53, 50) * t + Q(16, 25) * t**2 - Q(9, 25) * t**3
    r = P([0, 1])
    aa = -F(A, r, r, 6 + 0 * r)[1] / 2
    bb = Q(203, 25) - 7 + Q(10, 3) - F(A, r, r, 4 + 0 * r)[1]
    cc = Q(75, 64) - Q(11, 25)
    assert min(aa, bb, cc) > 0
    print("short slopes", aa, bb, cc, flush=True)
    fx = F(A, x, 0 * y, u)
    deriv = sum(c * r ** a[2] for a, c in fx.to_dict().items() if a[0] == 1)
    price = F(A, 0 * r, 0 * r, r)
    for i, d in enumerate((6 + 2 * u, 8 + 2 * u, 10 + 2 * u, 12 + u * (4 + 4 * (x + y)))):
        e = (4, 6, 4, 6)[i]
        loss = (Q(7, 2) - e) * price - deriv
        if not i:
            assert loss(6) == aa
        print("positive rate", i, segment(loss, Q(6 + 2 * i), Q(8 + 2 * i if i < 3 else 24)))
        val = lambda f: sum(v * d**k for k, v in enumerate(f.coeffs()))
        h = (1 - x) * (1 - y)
        rhs = g(x) * g(y) * (h ** (e - 2) * val(price) - h**30 * (x + y) * val(loss))
        show(rhs - F(A, x, y, d), f"long {i}")

    def v(i, j, r):
        return r * (1 - r) * (bb * (1 - r) ** 10 + cc * r**10) + aa * (i + j) * r**10

    a, b, c = 1 - x, 1 - x * y, 1 - x * y * u
    S = (
        g(c) * F(A, a, b, 4 + 2 * c)
        + y**2 * u**2 * g(a) * F(A, b, c, 4 + 2 * a)
        + u**2 * g(b) * F(A, c, a, 4 + 2 * b)
    )
    T = (
        g(a)
        * g(b)
        * g(c)
        * x**2
        * u
        * (V(b) * V(c) + y**3 * V(a) * V(c) + y**3 * u**3 * V(a) * V(b))
    )
    K = (
        g(a)
        * g(b)
        * g(c)
        * x**12
        * y**6
        * (v(a, b, c) + y**8 * u**8 * v(b, c, a) + u**8 * v(c, a, b))
    )
    show(-S - T - K, "short")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
