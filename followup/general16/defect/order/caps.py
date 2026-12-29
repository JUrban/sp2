"""Upper integrals by polar coordinates. Every rounding is outwards."""

from math import comb, isqrt
from fractions import Fraction as Q
import json
from pathlib import Path

S = 10**18
P0 = 3141592653589793 * 1000
P1 = P0 + 1000


def ceil(x, y):
    return -(-x // y)


def close(x):
    return isqrt(x.numerator // x.denominator)


def rad(x):
    return close(x * S * S)


def atan_inv(n):
    a = sum(Q((-1) ** i, (2 * i + 1) * n ** (2 * i + 1)) for i in range(22))
    return a, a + Q(1, 45 * n**45)


def pi():
    a, b = atan_inv(5)
    c, d = atan_inv(239)
    assert P0 < S * (16 * a - 4 * d) < S * (16 * b - 4 * c) < P1
    return 4**7 * S * S // (comb(14, 7) * P1), ceil(4**7 * S * S, comb(14, 7) * P0)


def moment(x, n=6):
    return sum((-1) ** i * comb(n, i) * x ** (2 * i + 1) / (2 * i + 1) for i in range(n + 1))


def Q0(t):
    return 4 - t * t / 4


def cosine(s, t, u, A):
    x = s - t * u / 4 if A else -u + t * s / 4
    w = Q0(t) * Q0(u if A else s)
    assert x * x <= w
    return 1 + rad(x * x / w) if x > 0 else -rad(x * x / w)


def rho(c, m):
    z = [c + (2 - c) * i / m for i in range(m + 1)]
    B = [cosine(Q(2), c, v, 1) for v in z[:-1]] + [cosine(Q(s), c, c, 1) for s in (1, 0, -1)]
    D = (
        [cosine(Q(2), v, v, 0) for v in z[:-1]]
        + [cosine(Q(2), w, c, 0) for w in z[1:]]
        + [cosine(Q(2), Q(2), Q(2), 0)]
    )
    D1 = [max(cosine(Q(1), v, c, 0) for v in (c, Q(2))), cosine(Q(1), Q(2), Q(2), 0)]
    D0 = [cosine(Q(0), c, c, 0), cosine(Q(0), c, Q(2), 0)]
    return B, D, D1, D0


class Polar:
    def __init__(self, n=4000):
        self.n = n
        N = n * n
        self.grid = [0] + [1 + isqrt(N * S * S // (N - i * i)) for i in range(1, n)]
        self.grid[0] = S

    def __call__(self, a, b, V):
        n = self.n
        z = [ceil(v * n, S) for v in V]
        assert 0 < a <= S and b > 0 and (max(z) <= 0 or a == b)
        if b >= S:
            return [0] * len(z)
        m = max(z)
        A = (a * a + b * b) * n * n
        B = 2 * a * b * n
        N = n * n
        ans = {}
        total = 0
        for j in range(m, -n, -1):
            # T increasing. Unscaled 1-(a^2+b^2-2abv)/(1-v^2).
            t = S * S - (A - B * j) // (N - j * j)
            if t <= 0:
                break
            assert j > 1 - n
            # upper sum in units S^14
            ans[j] = total
            total += t**6 * (1 + isqrt(t)) * self.grid[max(j, 1 - j)]
        # endpoint j is upper limit. subtract the integral over larger j
        return [ceil(total - ans.get(j, total), 2 * P0 * n * S**12) if j in ans else 0 for j in z]


def integrate(cfg, m=24, n=4000, subs=8):
    c = Q(9, 5)
    L = 200 * subs
    g0, g1 = pi()
    BB, DD, D1, D0 = rho(c, m)
    RR = [DD, D1, D0]
    A = 0
    B = [0] * len(BB)
    D = [[0] * len(u) for u in RR]
    lens = Polar(n)
    for j, (aa, k) in enumerate(cfg):
        a = aa * S // 1000
        assert S // 3 < a < S and k >= 1
        TC = (1 - moment(Q(a, S)) / moment(Q(1))) / 2
        C = lens(a, a, BB)
        for i in range((10 + j) * subs, (11 + j) * subs):
            top = L * L - i * i
            low = L * L - (i + 1) ** 2
            wh = ceil(g1 * top**6 * (isqrt(top * S * S) + 1), L**13 * S * (k + 1))
            wl = g0 * low**6 * isqrt(low * S * S) // (L**13 * S * (k + 1))
            A += wl * (TC.numerator * S // TC.denominator)
            for ii, z in enumerate(C):
                B[ii] += ceil(wh * z, 2 * k)
            for r, rows in enumerate(RR):
                s = 2 - r
                b = isqrt(i * i * (4 - s) * S * S // ((L * L - i * i) * (4 + s)))
                cv = lens(a, b, rows)
                for ii, z in enumerate(cv):
                    D[r][ii] += wh * z
    p = [2 * B[i] + D[0][i] + D[0][m + i] for i in range(m)]

    w = [max(p), 2 * (B[m] + D[1][0]), 2 * (B[m + 1] + D[2][0]), 2 * (B[m + 2] + D[2][0])]
    h = [D[0][-1], D[1][-1], D[2][-1]]
    return [ceil(S * S * L, 2 * A)] + [ceil(x * 10**10, 2 * A) for x in w + h]


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    data = json.loads(Path(__file__).with_name("scores.json").read_text())
    assert len(data) == 2
    for j, (cfg, price) in enumerate(
        zip(
            data,
            [
                [3200, 56900000, 1000000, 20000, 100, 5300000, 300, 10],
                [4400, 39000000, 680000, 34000, 100, 3200000, 30, 10],
            ],
            strict=True,
        )
    ):
        assert len(cfg) == 175 and all(type(a) == type(k) == int for a, k in cfg)
        out = integrate(cfg)
        print("Upper bounds", j, *out, flush=True)
        assert all(x <= y for x, y in zip(out, price, strict=True))
    print("Ordered contact test passed using polar coordinates")


if __name__ == "__main__":
    main()
