"""Projection tests for contacts with products <= -193/100 or in {-1,0,1,2}."""

from pathlib import Path
import sys, json

home = Path(__file__).resolve().parent
sys.path.insert(0, str(home.parent / "average"))
from projections import Q, P, x, u, v, idx, energy, up, positive, sturm, N

# Entries are (100X, 100H).
table = [
    (315, 75),
    (320, 250),
    (325, 750),
    (328, 1350),
    (330, 1850),
    (332, 2550),
    (333, 2950),
    (334, 3400),
    (335, 3900),
    (336, 4450),
    (337, 5050),
    (338, 5750),
    (339, 6500),
    (340, 7300),
    (341, 8200),
    (342, 9200),
    (343, 10250),
    (344, 11400),
    (346, 14100),
    (348, 17200),
    (350, 20800),
    (352, 25300),
    (354, 30300),
    (356, 36000),
    (358, 42500),
    (360, 50000),
    (362, 58000),
    (364, 67000),
    (366, 70000),
    (368, 70000),
    (372, 70000),
    (375, 70000),
    (380, 70000),
    (385, 70000),
]
cut = Q(193, 100)


def close(row, lo, hi):
    mu, L = energy([P([t]) for t in row])
    assert (
        mu.degree() == L.degree() == 0 and N * mu[0] > 8 and (N * mu[0] - 8) ** 2 > N * 700 * L[0]
    )
    pair = sum(t * (x / 2) ** i * ((16 - x * x) / 4) ** (j // 2) for t, (i, j) in zip(row, idx))
    sturm(4 - pair, lo, hi)
    assert row[0] < 0 and 2 * hi < cut - 1
    # (1,-1) and (2,b), up to exchange. Clear (16-s^2)^3.
    d = 16 - x * x
    f = sum(t * 2**j * d ** (3 - j // 2) for t, (i, j) in zip(row, idx) if not i)
    sturm(-f, lo, hi)
    s = lo + (hi - lo) * u
    z = 4 * v - 2
    g = sum(
        t * z**i * (s * z - 4) ** j * (16 - s * s) ** (3 - j // 2) for t, (i, j) in zip(row, idx)
    )
    print("Near opposite", lo, hi, positive(-g))


def ordinary(row, lo, hi, H):
    def val(a, b):
        return sum(t * (a + b) ** i * (a - b) ** j for t, (i, j) in zip(row, idx))

    assert 4 * hi < (1 + cut) ** 2 and 0 < lo < hi <= Q(17, 10)
    for a in range(-1, 3):
        for j in range(-1, 3):
            if (a + j) ** 2 <= 4 * hi:
                assert val(a, j) < 0
    for j in range(3):
        # (a,j), a<=-cut. Projection of the first marked step perpendicular
        # to the second gives this range, increasing with the upper limit on r.
        t = j * (1 - hi / 8)
        m = up(hi * (16 - hi) * (4 - Q(j * j, 4)) / 16)
        l = -t - m
        r = min(-cut, -t + m)
        if l <= r:
            sturm(-val(x, j), l, r)
    mu, L = energy([t * x**i * (16 - x * x) ** (j // 2) for t, (i, j) in zip(row, idx)])

    def even(f):
        assert not any(list(f)[1::2])
        return P(list(f)[::2])

    pair = sum(t * (x / 2) ** i * (8 - x / 2) ** j for t, (i, j) in zip(row, idx))
    for f in [N * even(mu), N * even(mu) - 2 * pair]:
        sturm(f, lo, hi)
        sturm(f**2 - N * H * even(L), lo, hi)
    print("Squared sum", lo, hi, "cost", H)


def verify():
    data = json.loads((home / "projections.json").read_text())
    assert len(data) == len(table) + 2 and all(len(r) == len(idx) for r in data) and N == 4010
    rows = [[Q(t, 10**10) for t in r] for r in data]
    close(rows[0], Q(0), Q(1, 4))
    close(rows[1], Q(1, 4), Q(45, 100))
    assert Q(45, 100) ** 2 > Q(1, 5)
    a = Q(1, 5)
    H0 = Q(700)
    for row, (X, H) in zip(rows[:1:-1], reversed(table)):
        end = 8 - Q(X, 50)
        assert Q(H, 100) <= H0
        H0 = Q(H, 100)
        ordinary(row, a, end, H0)
        a = end


if __name__ == "__main__":
    verify()
