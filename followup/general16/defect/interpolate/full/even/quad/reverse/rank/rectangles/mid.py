"""Check the special height one half, dimension seven, using fractions only."""

from fractions import Fraction as Q


def z(d, x, m):
    v = [Q(1), x]
    for j in range(1, m):
        v.append(((2 * j + d - 2) * x * v[-1] - j * v[-2]) / (j + d - 2))
    return v


def solve(y):
    # Evaluate at t=0,...,5 on the unnormalized product scale
    a = [z(7, Q(2 * t - 1, 7), 5) + [y(t)] for t in range(6)]
    for i in range(6):
        a[i] = [x / a[i][i] for x in a[i]]
        for k in range(6):
            if k != i:
                a[k] = [x - a[k][i] * u for x, u in zip(a[k], a[i], strict=True)]
    return [v[-1] for v in a]


def run():
    def poly(t):
        return Q((5 * t + 4) * (t + 3) * t * (t - 1) * (t - 2), 12)

    coeff = solve(poly)
    print("degree five", *coeff)
    assert min(coeff) > 0
    assert [poly(t) for t in range(-3, 3)] == [0, 12, 1, 0, 0, 0]
    assert poly(4) == 336 and Q(336 + 84) / coeff[0] < 85
    b = [Q(c, 31) for c in [198, 425, 375]]
    for t in map(Q, ["-3/4", "-2/5", "-1/20", "3/10"]):
        assert 1 + sum(x * y for x, y in zip(b, z(6, t, 3)[1:], strict=True)) <= 0
    diagonal = 1 + sum(b)
    print("cap diagonal", diagonal)
    assert diagonal < 34
    # h1 = -30/sqrt(240), h2 = -8/5, h3 = -27/sqrt(240).
    w = [Q(-30), Q(-8, 5), Q(-27)]
    for v in [-11, -4, 3]:
        # Z_1, Z_2, Z_3 at v/sqrt(240), divided by sqrt(240) in odd degrees
        h1 = Q(v, 240)
        h2 = (6 * v * h1 - 1) / 5
        h3 = h1 * (8 * h2 - 2) / 6
        dot = sum(x * y * u for x, y, u in zip(b, w, [h1, h2, h3], strict=True))
        print("cross", v, dot)
        assert dot > Q(299, 100)
    total = sum(
        b[j] * w[j] ** 2 * (4 + 12 * v) / (1 if j == 1 else 240)
        for j, v in enumerate(z(6, Q(-1, 6), 3)[1:])
    )
    print("hole cost", total)
    assert total < 306 and 24 + 8 * Q(299, 100) - Q(306, 24) > diagonal
    assert 33 <= 12 * (7 - 4) and 23 <= 12 * (7 - 5) and 6 <= 12 * (7 - 6)


if __name__ == "__main__":
    assert __debug__
    run()
