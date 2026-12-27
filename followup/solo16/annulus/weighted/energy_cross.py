"""Independent final calculation by monotonicity on subintervals of U."""

from weights_cross import A, D, R, at


def marks(d):
    n = 4320 - d
    v = R(n, 2) if d > 1600 else D.intercept(d) + 2160 * (R(2501, n) - R(".566"))
    return v * R(".00031") * 1210000 / 2160


J = [marks(d) for d in range(4321)]
L = R(".0002135")
assert min(b - a for a, b in zip(J, J[1:])) > -R(".09")
for _, q, s, w, p, z in D.costs + A.new:
    base = w + R("1.189") - 3 - 8 * max(0, p - R(".375"))
    assert base + L * (R(".35") * 3900 + 198 - R(".02") * 8640) > R(".09")


def use(X, t, u, defects, cap):
    n = 4320 - t
    d = u + t
    if t == 1:
        assert u == 1 and not defects
        value = R("13.2")
    else:
        lower = R(8 * u * (u - t), d)
        value = min(
            q * t
            + s
            + R(".006") * t * t
            + w * u
            + z * defects
            + (R(".375") - p) * (lower if p > R(".375") else cap)
            for y, q, s, w, p, z in D.costs + A.new
            if y >= X
        )
    pairs = (R(".35") * n + 198) * u + R(".8") * defects + R(".02") * (n - u) * d
    total = value + R(".53") * t + J[d] + R("1.189") * u + L * pairs
    total += (6 * (n * t - 2160 * u) + R(".62") * (n * t + R("3.4") * defects)) / 4320
    assert total < (R(368, 9) + R(".21")) * t, (t, u, X, total / t)
    return total / t


def middle():
    worst = 0
    for t in range(300, 420):
        n = 4320 - t
        budget = n * (125 + R(27, 20) * (t - 300))
        worst = max(worst, use(4, t, n, budget, 8 * n))
    print("Maximum for 3901 through 4020 contacts", worst)


def taller():
    assert 300 + 45 * R("3.34") < 454
    assert at(D.odd, 4) == 720
    assert 2 + 1 + 1 / R("2.6") > R("3.38")
    assert R("3.38") * 40 >= 134 and R("3.38") * 44 >= 148
    count = 0
    largest = 0
    subsets = [
        (0, 66, 40, R(".099"), [(x, c, b) for x, c, _, _, _, b in D.cuts]),
        (67, 73, 44, R(".149"), A.limits[:-1]),
        (74, 4320, 45, R(".161"), A.limits[:-1]),
    ]
    for bottom, top, M, increment, intervals in subsets:
        previous = 0
        for X, base, H in intervals:
            rho = base + increment
            assert (
                R("3.34") * M + 270 * R("5.66") + 6 * at(D.odd, X) / (X + R("2.828")) <= 270 * rho
            )
            if rho >= 8:
                assert previous > R("3.34") * M
            h = previous
            previous = H
            for t in range(1, 300):
                n = 4320 - t
                m = min(top, n)
                if rho < 8:
                    m = min(m, (n * (t - h)) // (270 * (8 - rho)), ((8 + rho) * t) // (8 - rho))
                m -= (m + t) % 2
                if m < bottom:
                    continue
                for u in (
                    range(bottom + (bottom + t) % 2, m + 1, 2) if top <= 66 and t <= 7 else [m]
                ):
                    if (t - h) * n < 270 * (8 - rho) * u:
                        continue
                    upper = rho * u
                    if top <= 66 and t <= 7:
                        if X == R("3.2") and u <= 30 and (t - R("1.1")) * n < 270 * (8 - rho) * u:
                            continue
                        for z, c, a, b, g in D.small:
                            if X <= z:
                                upper = min(upper, u * (c * (u - 1) + a + b + g))
                        if upper * (u + t) < 8 * u * (u - t):
                            continue
                    defects = u * min(M, max(0, u - 1))
                    largest = max(largest, use(X, t, u, defects, upper))
                    count += 1
    print(count, "small cases and upper endpoints passed. Maximum cost ratio", largest)


if __name__ == "__main__":
    middle()
    taller()
