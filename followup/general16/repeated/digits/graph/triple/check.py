"""Exact numerical checks for triple.tex, including an independent construction.

Mathematical arguments such as the operator norm bound and distribution
on a torus are not verified here. Requires Python 3, no dependencies.
"""

from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd


def gram():
    m = 112
    m1 = m * (1 - Q(16, 20**2))
    assert m - 40 - 4 > 256 // 4 + 2
    assert (m1 - 18 - 2 - Q(256, 3)) ** 2 > Q(4, 3) and m1 - 20 > Q(256, 3)
    m2 = m1 * (1 - Q(4, 3 * 9**2))
    assert m2 - 1 - 36 > 66
    h = (1 - Q(1, 81)) * m2 - 2
    assert h > Q("102.4") and (256 / h) ** 2 < Q(25, 4)
    print("Gram", m1, m2, h)
    for k in range(3, 17):
        assert Q(2, k) * (1 - Q(256, k) / Q("102.4")) > Q(1, 10)
    for k in range(17, 21):
        assert Q((k + 3) // 4, k) <= Q(5, 17)
    assert Q(19, 50) * (1 - 256 * Q(5, 17) / Q("102.4")) > Q(1, 10)
    # sin(pi/8)^2=(2-sqrt(2))/4
    assert (2 - 4 * Q(19, 50) ** 2) ** 2 > 2
    for start, bound in [("102.4", "2.5"), ("109.5", "1")]:
        x = Q(start)
        assert max(x / (x - 96) ** 2, 100 / x) <= Q(bound)
    print("Sine comparison passed")


def sharp():
    # Coordinates multiplied by two. Compute M and M^t on generators
    # of L and verify the ambient containment and all phase identities.
    def member(v):
        return all(all((k - w[0]) % 2 == 0 for k in w) and sum(w) % 4 == 0 for w in [v[:8], v[8:]])

    def dot(u, v):
        return Q(sum(x * y for x, y in zip(u, v)), 4)

    def image(v, sign=1):
        a = []
        for i in range(0, 16, 2):
            x, y = v[i : i + 2]
            a.extend([x - sign * y, sign * x + y])
        return a

    def roots8():
        for i, j in combinations(range(8), 2):
            for x, y in product([-2, 2], repeat=2):
                v = [0] * 8
                v[i] = x
                v[j] = y
                yield v
        for v in product([-1, 1], repeat=8):
            if sum(v) % 4 == 0:
                yield list(v)

    b = ([2] + [0] * 7) * 2
    c = [1] * 8 + [0] * 8
    bc = [x - y for x, y in zip(b, c)]
    assert dot(b, b) == dot(c, c) == 2 and dot(bc, bc) == 3
    assert dot(b, c) == Q(1, 2) and member(c) and not member(b)
    assert member(image(b, -1))  # 2b in A
    roots = [r + [0] * 8 for r in roots8()] + [[0] * 8 + r for r in roots8()]
    assert len(roots) == 480
    for v in roots:
        assert member(v) and member(image(v)) and member(image(v, -1))
        assert image(image(v, -1)) == [2 * x for x in v]
        assert dot(image(v), image(v)) == 4
        assert dot(bc, image(v)) % 1 == 0
    print("Example: checked", len(roots), "roots and masses", 128, 1, 1)


def labels():
    beta = Q("15.9") / 112
    assert Q("15.9") - beta > Q("15.6")
    assert Q(3 * 200**2, 4 * 10**6) < 1 and Q(51, 100) ** 3 < beta
    area = Q("0.1419")
    assert beta - 4 * Q(17000) ** (-197) > area
    assert 8 * area - 1 > Q(1, 9)
    assert 20 / Q("3.14") ** 3 < Q("0.65") < (8 * area - 1) * 5
    assert 7**7 < 2**20
    cap = Q(4, 3) + Q(5, 5) + Q(6, 9) + Q(6, 15)
    assert 98 * area > 7 + 2 * cap
    chain = [sum(Q(j - h, 3**h) for h in range(1, j)) for j in range(8)]
    values = [chain[j] + chain[7 - j] + Q(2 * j, 5) for j in range(4)]
    assert max(values) < cap
    print("Two chains", *(str(q) for q in values))
    # Separate direct enumeration of a small patch of odd ratios.
    words = range(1, 33, 2)
    costs = {(a, b): Q(gcd(a, b) ** 2, a * b) for a, b in combinations(words, 2)}
    best = max((sum(costs[pair] for pair in combinations(v, 2)), v) for v in combinations(words, 7))
    assert best[0] < cap
    print("Odd words through 31:", str(best[0]), best[1])


if __name__ == "__main__":
    gram()
    sharp()
    labels()
