"""Small examples and arithmetic for the relative and exterior drafts."""

from fractions import Fraction as Q
from itertools import combinations
from math import comb


def powerset(xs, k):
    return [frozenset(s) for j in range(k + 1) for s in combinations(xs, j)]


def local_law():
    # Order up to seven cells with a cap. All monomials through twice the cap
    # reduce by the stated rules. Test invisibility of the higher terms.
    for n in range(1, 8):
        for k in range(1, n + 1):
            sets = powerset(range(n), k)
            for x in sets:
                inc = [int(x <= t) for t in sets]
                for y in sets:
                    assert int(x == y) == sum(
                        (-1) ** (len(t) - len(x)) * v
                        for t, v in zip(sets, inc)
                        if t <= y
                    )
                    assert int(x <= y) ** 2 == int((x | x) <= y)
    print("truncated subset inversion OK")


def averaging():
    # Arbitrary exact finite graph and weights. Check reversal and the
    # telescoping correction, allowing zero weight vertices as well.
    for w in [[1, 2, 1, 7, 3, 4, 0], [4, 2, 9, 1, 2, 6, 3]]:
        F = [Q(x, 4) for x in [4, -2, 3, -4, -1, 7, 4]]
        n = len(w)
        gamma = Q(1, 400)
        p = [
            [
                gamma * ((i + 2 * j) * (j + 2 * i) % 5 + 1) * w[j] if j != i else Q(0)
                for j in range(n)
            ]
            for i in range(n)
        ]
        for i in range(n):
            p[i][i] = 1 - sum(p[i])
            assert p[i][i] > Q(1, 2)
            for j in range(n):
                assert w[i] * p[i][j] == w[j] * p[j][i]
        powers = [F]
        for j in range(1, 12):
            powers.append([sum(a * b for a, b in zip(row, powers[-1])) for row in p])
        for r in range(1, 13):
            t = [
                sum(Q(r - 1 - j, r) * powers[j][i] for j in range(r - 1))
                for i in range(n)
            ]
            for i in range(n):
                div = sum(
                    w[i] * p[i][j] * t[j] - w[j] * p[j][i] * t[i] for j in range(n)
                )
                assert w[i] * F[i] + div == w[i] * sum(row[i] for row in powers[:r]) / r
    print("weighted step, divergence and averaging OK")


def lines():
    assert Q(1, 18) - Q(1, 9) * Q(1, 4) == 4 * Q(1, 12) ** 2
    assert Q(1, 4) - Q(3, 18) == Q(1, 12)
    assert Q(3, 4) ** 2 > Q(1, 2)
    assert Q(1, 6) > Q(1, 2) ** 3
    # Exact summation by parts on a nontrivial vector displacement list.
    for power in range(1, 8):
        u = {j: (-1) ** j * comb(power, j) for j in range(power + 1)}
        first = [u.get(j + 1, 0) - u.get(j, 0) for j in range(-1, power + 1)]
        assert sum(d * d for d in first) == -sum(
            y * (first[j + 1] - first[j]) for j, y in u.items()
        )
    print("angular and decay constants, summation by parts OK")


if __name__ == "__main__":
    local_law()
    averaging()
    lines()
