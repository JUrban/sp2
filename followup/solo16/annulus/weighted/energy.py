"""Final comparison above 3900 contacts, enumerating all integer cases."""

from weights import A, D, Q, x, odd, costs, L


def middle():
    # The upper estimate increases in U, so put U=n.
    assert min(D.mark(d + 1) - D.mark(d) for d in range(300, 4320)) > -Q(9, 100)
    assert Q(3427 + 1189, 1000) - 3 - 8 * Q(51, 1000) - L * Q(2, 100) * 8640 > Q(9, 100)
    best = Q(100)
    for n in range(3901, 4021):
        d = 4320 - n
        b = n * (125 + Q(135, 100) * (d - 300))
        P = (Q(35, 100) * n + 198) * n + Q(8, 10) * b
        e = Q(8 * n * (n - d), 4320)
        cost = (
            Q(78416 - 270 * d, 100)
            + Q(6 * d * d + 3427 * n, 1000)
            - Q(51, 1000) * e
            + Q(59, 10000) * b
        )
        cost += Q(53, 100) * d + Q(1189, 1000) * n + L * P
        cost += (Q(662, 100) * n * d - 6 * 2160 * n + Q(2108, 1000) * b) / 4320
        gap = Q(368, 9) + Q(71, 100) - cost / d
        assert gap > Q(1, 2), (n, gap)
        if gap < best:
            best = gap
            loc = n
    print("All 120 intermediate contact counts passed, least margin", best, "at", loc)


def upper():
    N = 10**6 * 4320
    alpha = int((Q(368, 9) + Q(71, 100)) * N)
    assert 9 * alpha == (368 + 9 * Q(71, 100)) * N
    price = [int((D.mark(d) * N).ceil()) for d in range(4321)]
    assert 300 + 45 * Q(334, 100) < 454
    assert 45 * Q(334, 100) < 275
    assert (3 + Q(10, 26)) > Q(338, 100)
    intervals = [(10 * X, r, 10 * h) for X, r, _, _, _, h in D.intervals]
    best = Q(100)
    count = 0
    # m is the cap for B/U. The first-moment bound gives B <= U*(2*U+2)/3.38.
    for left, right, m, inc, tab in [
        (0, 66, 40, 99, intervals),
        (67, 73, 44, 149, A.cuts),
        (74, 4320, 45, 161, A.cuts),
    ]:
        assert m == 45 or Q(200 * right + 200, 338) <= m
        for X, r, _ in tab:
            t = Q(X, 1000)
            assert Q(566, 100) + odd(t) / (45 * (t + Q(2828, 1000))) + m * Q(334, 27000) <= Q(
                r + inc, 1000
            )
            if X <= 3700:
                assert r + inc < 8000
        for delta in range(1, 300):
            n = 4320 - delta
            h = 0
            for X, rho0, next_h in tab:
                rho = rho0 + inc
                tables = [p for p in costs if 10 * p[0] >= X]
                upper = min(n, right)
                if rho < 8000:
                    upper = min(
                        upper,
                        (10 * (100 * delta - h) * n) // (270 * (8000 - rho)),
                        ((8000 + rho) * delta) // (8000 - rho),
                    )
                for u in range(left + (delta + left) % 2, upper + 1, 2):
                    H = 110 if X == 3200 and u <= 30 else h
                    if 10 * (100 * delta - H) * n < 270 * (8000 - rho) * u:
                        continue
                    d = delta + u
                    lo = 8000000 * u * (u - delta)
                    hi = rho * 1000
                    if X <= 3200:
                        hi = min(hi, 163000 * (u + 19))
                    if X == 3180:
                        hi = min(
                            hi,
                            19830 * (u - 1) + 37430 + 1358630 + 4544690,
                            7290 * (u - 1) + 68260 + 1009290 + 5258010,
                        )
                    hi *= u * d
                    if lo > hi:
                        continue
                    a = min(m, max(0, u - 1))
                    if delta == 1:
                        assert u == 1
                        shell = 13200000 * d
                    else:
                        shell = 10**30
                        for _, q, s, w, p, z in tables:
                            cost = (
                                10000 * (s + q * delta)
                                + 6000 * delta**2
                                + (1000 * w + 100 * z * a) * u
                            ) * d
                            cost += ((375 - p) * (hi if p < 375 else lo) + 999) // 1000
                            shell = min(shell, cost)
                    perp100 = (35 * n + 19800 + 80 * a) * u + 2 * (n - u) * d
                    mark = (2135 * perp100 + 999) // 1000
                    due = 4320 * (shell + (530000 * delta + 1189000 * u + mark) * d)
                    due += (6620000 * n * delta + (2108000 * a - 6000000 * 2160) * u + price[d]) * d
                    gap = alpha * delta * d - due
                    assert gap * 2 >= N * delta * d, (delta, u, X, float(gap / (N * delta * d)))
                    count += 1
                    if gap * best.denominator < best.numerator * N * delta * d:
                        best = Q(gap, N * delta * d)
                        where = delta, u, X
                h = next_h
    print(count, "cases passed, least margin", best, "at", where)


if __name__ == "__main__":
    middle()
    upper()
