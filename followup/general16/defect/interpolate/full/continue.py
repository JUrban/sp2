"""Diagnostics only. Test continuation by independent modular identities."""

from functools import lru_cache
import math
from mpmath import mp
import numpy as np
from scipy.special import roots_legendre

mp.dps = 100
PI = mp.pi
SAMPLES = np.r_[1.45, 1.63, 1.84, 2.1, 2.64, 3.55, 5.5, 8.75, 16.3]


@lru_cache(None)
def data(z):
    # Evaluate all three fourth powers via the product, keeping the log branches.
    q = mp.expjpi(z)
    al = mp.log(16) + mp.j * PI * z
    bl = cl = mp.mpc(0)
    step = q * q
    odd = q
    for _ in range(math.ceil(245 / (2 * float(PI * z.imag))) + 3):
        even = odd * q
        u = 4 * mp.log1p(-even)
        al += u + 8 * mp.log1p(even)
        bl += u + 8 * mp.log1p(odd)
        cl += u + 8 * mp.log1p(-odd)
        odd *= step
    a, b, c = map(mp.exp, (al, bl, cl))
    assert abs((a + c - b) / b) < mp.mpf("1e-49")
    ell = al - bl
    h = c * c / (a * b)
    return (
        complex(h),
        complex(a * b * c * c / (4 * PI)),
        complex(-2 - (a + b) * ell / c),
        complex(ell),
    )


def reduce_matrix(a, b, c, d):
    # Return sigma and n from the Euclidean algorithm in U,V.
    assert a * d - b * c == 1 and b % 2 == 0
    sig = 1
    n = 0
    while c:
        k = (2 * c * a + a * a) // (2 * a * a)
        c, d = c - k * a, d - k * b
        if k % 2:
            sig = -sig
            n = -n
        if not c:
            break
        j = (a * c + c * c) // (2 * c * c)
        a, b = a - 2 * j * c, b - 2 * j * d
        n -= j
    assert a == d and abs(a) == 1
    return sig, (b // (2 * a) - n) * sig


def edges(z):
    # The base point i lies outside every nonvertical circle.
    x, y = z.real, z.imag
    for j in range(-int(abs(x) + 4), int(abs(x) + 4)):
        if j == 0:
            continue
        side = int(x + 2 * j > 0) - int(j > 0)
        if side:
            yield side, (1, 2 * j, 0, 1)
    K = int(0.5 / y)
    for a in range(1, K + 1, 2):
        for k in range(1, K // a + 1):
            for c in (-k, k):
                for b in range(
                    2 * math.floor(-a * (x + 1) / 2) - 2, 2 * math.ceil(a * (1 - x) / 2) + 3, 2
                ):
                    if (1 + c * b) % a:
                        continue
                    d = (1 + c * b) // a
                    if (x + b / a) * (x + d / c) + y * y < 0:
                        yield (-1 if c > 0 else 1), (a, b, c, d)


class Formula:
    def __init__(self, order):
        gaps = [
            0.022,
            0.03,
            0.04,
            0.05,
            0.07,
            0.1,
            0.15,
            0.22,
            0.35,
            0.5,
            0.75,
            1,
            1.4,
            1.9,
            2.5,
            3.5,
            5,
            7,
            10,
            14,
            20,
            28,
            40,
            58,
        ]
        pieces = []
        for l, r in zip(gaps, gaps[1:]):
            # y and 1/y both vary slowly on each piece.
            N = max(1, math.ceil(2 * (max(r - l, 1 / l - 1 / r))))
            pieces.extend(np.linspace(l, r, N + 1)[:-1])
        pieces.append(gaps[-1])
        y = []
        w = []
        u, v = roots_legendre(order)
        for l, r in zip(pieces, pieces[1:]):
            y.extend(l + (r - l) * (1 + u) / 2)
            w.extend((r - l) * v / 2)
        y = np.array(y)
        g = np.maximum(y, 1 / y)
        q = np.exp(-np.pi * g)
        a, b, c = [np.ones_like(g) for _ in range(3)]
        for n in range(1, 13):
            a += q ** (n * (n + 1))
            b += 2 * q ** (n * n)
            c += 2 * (-1) ** n * q ** (n * n)
        a = 16 * q * a**4
        b = b**4
        c = c**4
        a, b, c = (
            np.where(y < 1, c / y**2, a),
            np.where(y < 1, b / y**2, b),
            np.where(y < 1, a / y**2, c),
        )
        self.x = c * c / (a * b)
        self.by = -2 - (a + b) * np.log(a / b) / c
        small = self.x < 0.1
        # Integrate M by a second Gauss rule at small x to avoid cancellation.
        X = self.x[small]
        self.by[small] = X * (
            (2 * ((1 + u) / 2) ** 2 / (4 + (1 - ((1 + u) / 2) ** 2) * X[:, None])) @ (v / 2)
        )
        self.base = np.exp(-np.pi * np.outer(SAMPLES, y)) * np.array(w) / (a * b * c)
        self.fac = 4 * np.sin(np.pi * SAMPLES) ** 2
        self.n = 0
        self.tot = 0

    @lru_cache(None)
    def eval(self, z):
        H, D, B, ell = data(z)
        r = self.base @ (D * (self.by - B) / (1 - H / self.x))
        for sign, (a, b, c, d) in edges(z):
            sig, n = reduce_matrix(a, b, c, d)
            j = c * z + d
            zp = (a * z + b) / j
            # Verify the logarithmic shift by the Jacobi products.
            shift = data(zp)[3] - sig * ell
            assert abs(shift - 2 * np.pi * 1j * n) < 2e-8
            self.n += 1
            if n:
                self.tot += 1
                r += sign * n * j**-8 * np.exp(1j * np.pi * SAMPLES * zp)
        return self.fac * r


def test(k):
    G = Formula(k)
    F = G.eval
    e1 = e2 = 0.0
    # Choose parameters on both sides of vertical and circular arcs.
    for z in [
        0.284 + 0.12j,
        0.715 + 0.074j,
        1.454 + 0.18j,
        -1.178 + 0.05j,
        2.217 + 0.11j,
        -0.53 + 0.193j,
        3.271 + 0.213j,
        0.303 + 0.031j,
        0.12 + 0.064j,
    ]:
        f = F(z)
        q = F(z / (1 - z)) / (1 - z) ** 8
        scale = 1 + np.max(abs(f))
        m = F(z - 2) + F(z + 2) - 2 * f + G.fac * np.exp(1j * np.pi * z * SAMPLES)
        e1 = max(e1, np.max(abs(q - f)) / scale)
        e2 = max(e2, np.max(abs(m)) / scale)
    print(
        "order",
        k,
        "crossings",
        G.n,
        "nonzero corrections",
        G.tot,
        "inversion shift",
        f"{e1:.3g}",
        "second difference",
        f"{e2:.3g}",
        flush=True,
    )
    return max(e1, e2)


if __name__ == "__main__":
    for k in (22, 48, 94):
        assert test(k) < 1e-8
