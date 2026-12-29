"""Independent numerical diagnostic on the CDF and density formulas.

Evaluate ordinary theta sums and differentiate on the real axis. No
rigorous check relies on this script. Needs mpmath and python-flint.
"""

from mpmath import mp
import check as c


def original(i, x):
    if i == 3:
        t = mp.jtheta(3, 0, mp.j * mp.exp(-x / 2)) ** 4
        U, Y = mp.re(t), mp.im(t)
        R = abs(t) ** 2
        return (U * (mp.pi - mp.arg(t)) + Y) / (Y**2 * R) - Y / (3 * R**2)
    a, b, d = [mp.jtheta(j, 0, mp.exp(-x)) ** 4 for j in (2, 3, 4)]
    l = mp.log(b / a)
    if i == 1:
        return ((a + b) * l - 2 * d) / (a * b * d**2)
    return ((a * a + 4 * a * b + b * b) * l - 3 * (b * b - a * a)) / (3 * a * b * d**3)


def compare(i, x):
    def f(j):
        return mp.diff(lambda t: original(i, t), x, j)

    def value(r):
        if i == 3:
            return 2 / mp.pi * (f(1 + r) - f(r))
        return (f(3 + r) - 2 * f(2 + r) + f(1 + r)) / 2

    y = c.arb(mp.nstr(x, 165))
    a = c.cdf(i, y)
    if y < c.arb.pi():
        q = (-(c.arb.pi() ** 2) / y).exp()
        b = c.low(i, y, q, 1)
        if i == 3:
            b *= y**2 * q * q.sqrt()
        else:
            b *= q**i / y**2
    else:
        z = (-y / 2).exp()
        b = c.high(i, y, z, 1) * z**2
    # Sample points are deliberately chosen with finite decimal inputs.
    ans = []
    for j, w in enumerate((a, b)):
        u = value(j)
        assert u > 0
        v = mp.mpf(w.mid().str(105, radius=False))
        ans.append(abs(u - v) / u)
    return ans


def main():
    c.ctx.prec = 400
    mp.dps = 160
    c.lo, c.hi, c.error = c.prepare(320)
    samples = [
        ".19",
        ".40",
        ".9",
        "1.8",
        "2.1",
        "2.8",
        "3.14",
        "3.142",
        "3.7",
        "5",
        "11",
        "22",
        "40",
    ]
    for i in [1, 2, 3]:
        data = [compare(i, mp.mpf(x)) for x in samples]
        errors = [max(z) for z in zip(*data)]
        print(
            i,
            len(data),
            "sample points. Maximum relative errors for CDF and density",
            *(mp.nstr(e, 4) for e in errors),
            flush=True,
        )
        assert max(errors) < mp.mpf("1e-49")
    print("PASS")


if __name__ == "__main__":
    main()
