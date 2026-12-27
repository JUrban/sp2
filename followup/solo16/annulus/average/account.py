"""Final integer check with average degree at most 32 on the unpaired contacts."""

import sys
from pathlib import Path

home = Path(__file__).resolve().parent
sys.path.insert(0, str(home.parent / "defects"))
import check as D
from check import Q, x, odd, expansion, lam

# X in thousandths, rho in thousandths and lower cost of exceeding X in hundredths.
cuts = [
    (3260, 6816, 66),
    (3300, 6872, 240),
    (3320, 6901, 400),
    (3350, 6946, 700),
    (3400, 7025, 1500),
    (3470, 7143, 3700),
    (3500, 7197, 6200),
    (3550, 7291, 10000),
    (3600, 7390, 15600),
    (3625, 7442, 19500),
    (3700, 7605, 27500),
    (3800, 7844, 42000),
]
new = (330, -88, 4237, 2339, 363, 150)
extra = (340, -90, 3365, 2600, 350, 160)


def constants():
    assert 420 > 310 + 32 * Q(334, 100)
    for X, rho, _ in cuts:
        t = Q(X, 1000)
        assert (
            Q(566, 100) + odd(t) / (45 * (t + Q(2828, 1000))) + 32 * Q(334, 27000)
            <= Q(rho, 1000)
            < 8
        )
    C = expansion(odd * (x + 3), 4, 15)[0]
    assert 3180 * (C * 3180 - 5760) > Q(51 * 32 * 4320, 10)
    assert Q(31, 100000 * 2160) * lam * 3180 * (1930 + 30 + 32) < Q(91, 100)
    end = (
        Q(501 + 194, 1000)
        + Q(127 * 3 + 215, 2000)
        + Q(42 * 2, 10000)
        + Q(48 * 32, 1000 * 4320)
        + Q(5 * 55 * 66 * 41, 1000 * 4320)
    )
    assert lam * end < Q(118, 100)
    print("Both endpoint charges and all row constants passed")
    D.joint([new], home)
    (f, _, _), _ = D.reconstruct()
    g = -f(-x) - Q(350, 360000) * D.W
    D.sturm(g + Q(16, 1000), 1, 2)
    p, r = divmod(g, x - 2)
    assert not r
    D.sturm(p, 2, Q(34, 10))


def verify():
    N = 4320 * 10**6
    alpha = int((Q(368, 9) + Q(71, 100)) * N)
    assert 9 * alpha == (368 + 9 * Q(71, 100)) * N
    price = [int((D.mark(d) * N).ceil()) for d in range(4321)]
    count = 0
    best = Q(100)
    # The earlier proof already covers U<=66 in this range of delta.
    for delta in range(1, 4321):
        n = 4320 - delta
        h = 0
        for X, rho, next_h in cuts if delta < 310 else [(4000, 8396, 0)]:
            tables = [p for p in [new, extra] + D.prices if 10 * p[0] >= X]
            maximum = n
            if rho < 8000:
                maximum = min(
                    n,
                    (10 * (100 * delta - h) * n) // (270 * (8000 - rho)),
                    ((8000 + rho) * delta) // (8000 - rho),
                )
            lower = 67 if delta < 310 else 0
            for u in range(lower + (delta + lower) % 2, maximum + 1, 2):
                assert delta > 1
                d = delta + u
                # Units 10^6 * d, keeping the sign of the lower estimate.
                e = 8000000 * u * (u - delta)
                hi = rho * 1000 * u * d
                value = 10**30
                for _, q, s, w, p, z in tables:
                    cost = (
                        10000 * (s + q * delta) + 6000 * delta**2 + (1000 * w + 3200 * z) * u
                    ) * d
                    cost += ((375 - p) * (hi if p < 375 else e) + 999) // 1000
                    value = min(value, cost)
                due = (
                    4320 * (value + (530000 * delta + 2090000 * u) * d)
                    + (6620000 * n * delta + (2108000 * 32 - 6000000 * 2160) * u + price[d]) * d
                )
                gap = alpha * delta * d - due
                assert gap * 2 >= N * delta * d, (delta, u, X, float(gap / (N * delta * d)))
                count += 1
                if gap * best.denominator < best.numerator * N * delta * d:
                    best = Q(gap, N * delta * d)
                    where = delta, u, X
            h = next_h
    print(count, "cases passed, minimum margin", best, "at", where)


if __name__ == "__main__":
    constants()
    verify()
