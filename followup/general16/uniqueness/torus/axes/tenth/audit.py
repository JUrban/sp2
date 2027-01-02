"""Exact arithmetic for the endpoint harmonic tests. Python 3.10+."""

from collections import Counter
from fractions import Fraction as F


def q(i):
    return ((i >> 4) & i).bit_count() % 2


def polar(i, j):
    return q(i) ^ q(j) ^ q(i ^ j)


D = [v for v in range(256) if q(v)]
assert len(D) == 120


def zonal(j, t, v):
    # Homogeneous polynomial of t=<x,y>, v=|x|^2|y|^2.
    if j == 0:
        return F(1)
    l, r = F(1), F(t)
    for k in range(1, j):
        l, r = r, ((2 * k + 14) * t * r - k * v * l) / (k + 14)
    return r


def section(a):
    # a is integral and represents twice a probing vector.
    # Return distributions by label at both squared lengths, t=4<x,y>.
    out = {m: {v: Counter() for v in D} for m in (3, 5)}
    for linear in range(1, 16):
        for const in (0, 1):
            # state = extra squared norm over the mandatory two,
            # parity of the integral part, syndrome, dot product
            states = {(0, 0, 0, 0): 1}
            for i, c in enumerate(a):
                h = const ^ ((linear & i).bit_count() & 1)
                new = Counter()
                for z in range(-2 - h, 3 + h, 2):
                    extra = (z * z - h) // 4
                    flip = ((z - h) // 2) & 1
                    for (n, p, s, t), val in states.items():
                        if n + extra <= 3:
                            new[n + extra, p ^ flip, s ^ (flip * i), t + c * z] += val
                states = new
            for (n, p, s, t), val in states.items():
                if p == 0 and n % 2:
                    out[n + 2][linear * 16 + s][t] += val
    return out


def theta(a):
    hist = section(a)
    A = sum(x * x for x in a)
    for m in (3, 5):
        assert {sum(count.values()) for count in hist[m].values()} == {
            512 if m == 3 else 18432
        }
    for l in (0, 2, 4, 6, 8, 10):

        def vec(m):
            values = {t: zonal(l, t, 4 * m * A) for j in hist[m].values() for t in j}
            return {v: sum(y * values[t] for t, y in hist[m][v].items()) for v in D}

        f, g = vec(3), vec(5)

        def proj(u, v):
            return (8 * u[v] - sum((-1 if polar(v, w) else 1) * u[w] for w in D)) / 24

        if l == 0:
            assert len(set(f.values())) == len(set(g.values())) == 1
        if l in (2, 4):
            assert not any(f.values()) and not any(g.values())
        if l < 10:
            assert not any(proj(u, v) for u in (f, g) for v in D)
        else:
            assert all(g[v] == 220 * f[v] - 256 * proj(f, v) for v in D)
            sign_rank = sum(proj(f, v) != 0 for v in D)
    print("Probe", a, "theta relations checked through ten, nonzero entries", sign_rank)
    return hist


def gram(hist):
    z = 17
    assert hist[3][z][12] == 1
    table = []
    for cat, num in [(0, 1), (1, 63), (2, 56)]:
        dat = [hist[3][v] for v in D if (0 if v == z else 1 + polar(z, v)) == cat]
        assert len(dat) == num and all(x == dat[0] for x in dat)
        table.append(dat[0])
        print("Row", cat, num, sorted(dat[0].items()))

    def moments(l):
        return [sum(c * zonal(l, F(t, 12), 1) for t, c in row.items()) for row in table]

    for l in (0, 2, 4, 6, 8, 10):
        d, e, f = moments(l)
        spectrum = (d + 63 * e + 56 * f, d - 9 * e + 8 * f, d + 3 * e - 4 * f)
        print("Degree", l, "Gram / 512", *spectrum)
        assert all(x >= 0 for x in spectrum)
        if l < 10:
            assert spectrum[1] == 0
        if l == 6:
            assert spectrum[0] == 0 and spectrum[2] > 0
        if l == 10:
            assert spectrum[1] > 0
            assert 224 * f / d == F(30464, 1261) and 1512 * e / d == -F(210168, 1261)
    for j in (0, 1):
        h = table[j]
        assert all(t % 4 == 0 for t in h)
        nums = [sum((t // 4) ** l * y for t, y in h.items()) for l in (0, 6)]
        assert nums == [512, [1728, 1008][j]]
        mid = [
            sum((-1 if t % 8 else 1) * (t // 4) ** l * y for t, y in h.items())
            for l in (0, 2)
        ]
        assert mid == [[-32, -288], [32, -192]][j]
    d, e, f = moments(10)
    assert 2 + (224 * f / 7 + 1512 * e / 27) / d == -F(70, 97)


def signs():
    # Bound blocks for 10 <= n <= a using rational bounds on n.
    x, y = F(10051, 1000), F(10052, 1000)

    def g(n):
        return n * n - 59 * n + 492

    assert g(x) > 0 > g(y)
    u = F(1, 7)
    v = (y - 2) / 56
    c = F(1, 27)
    h = (y - 3) * v / 27
    lo = [
        2 - 16 * v + 72 * c,
        2 - 16 * v + 24 * c,
        2 + 16 * u - 40 * h,
        2 + 96 * u - 216 * h,
        2 - 24 * h,
        2 + 32 * u + 104 * c,
    ]
    assert min(lo) > 0
    assert 2 * 4 * 63 * (2 + 128 * u + 240 * c) > (3024 * h) ** 2
    for z in [F(10), x, y]:
        assert 2 - 16 * (z - 2) / 56 + 8 * (z - 3) * (z - 2) / (56 * 27) == g(z) / 189
    print("Smallest of six elementary lower estimates", min(lo))
    print("a bracket", x, y, "normalized lower", x * F(3, 4) ** 8)
    # One shell at r=.03.
    r = F(3, 100)
    A = -56 + 504 * r * r
    C = -3024 * r + 15120 * r * r
    mu = (C - 27 * A) / (F(210168, 1261) + 27 * 56)
    cA = A + 56 * mu
    cC = C - F(210168, 1261) * mu
    assert mu > 0 and cC == 27 * cA < 0
    g0 = (8064 * r * r + F(30464, 1261) * mu) / cA
    h0 = -56 * (2 + 126 * r * r + 2 * mu) / cA
    n = F(981, 100)
    assert -5 < g0 < 0
    assert (n - 2) * (n - 3 + g0) > h0
    print("Single shell at r=.03", mu, g0, h0, "upper", n)
    # At the even optimum the normalized harmonic ratio six over four is eight.
    s4 = sum(k * zonal(10, i, 16) for i, k in enumerate([1710, 2048, 560, 0, 2]))
    s6 = sum(k * zonal(10, i, 24) for i, k in enumerate([17920, 30720, 10752, 2048]))
    assert s6 == 8 * s4 != 0
    print("Even shells", s4, s6)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("use assertions")
    # doubled coordinates: half support on odd indices, one minus at 1, outside at 0.
    h = theta([2, -1] + [i % 2 for i in range(2, 16)])
    gram(h)
    theta([2, 0, 1, 1] + [0] * 12)
    theta([((i * i + i + 3) % 7) - 2 for i in range(16)])
    signs()
