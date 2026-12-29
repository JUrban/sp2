"""Verify the finite Schur complement test by interpolation in x = p-5.
No third-party packages. Run python3 -ISB check.py.
"""

from fractions import Fraction as F
from itertools import permutations
from math import factorial


def require(condition):
    if not condition:
        raise ArithmeticError("failed exact comparison")


def table(p, j, h, k, use_L, use_g):
    """Multiply the forms through by T, assemble them from individual evaluations."""
    r = 2 * p - 1
    T = 20 * p * (p - 2) * (4 * p - 1) * (4 * p - 3) * (r - 2 + j)
    # From here D, L, w, delta have all been multiplied by T.
    L = use_L * (5 * (4 * p - 1) - 4) * (T // (5 * (4 * p - 1)))
    D = L + use_g * r * (T // (4 * p - 3))
    w = L if j == 2 else 0
    A = (p - 1) * D + w
    delta = []
    for i in range(p):
        a = (p - 1) * (i == h) + (i == k)
        value, rem = divmod(A * a - (D - w) - w * p * (i < 2), p * (p - 2))
        require(rem == 0)
        delta.append(value)
    require(sum(delta) == D and max(delta) < 3 * T)
    left = [0, 0, 0]
    right = [0, 0, 0]

    def form(z):
        u, b, c = z
        special = [b, c]
        result = 2 * (D - T // (10 * (4 * p - 1))) * u**2
        total = 2 * p * u
        for i in range(2):
            if i < j:
                result += (3 * T - delta[i]) * special[i] ** 2
                special[i] += u
            else:
                total += special[i]
                result += T * special[i] ** 2
        result += total**2 * (T // (r - 2 + j))
        result -= 2 * L * special[0] * special[1]
        rows = [2 * u * a for a in delta]
        for i in range(j):
            rows[i] -= L * special[1 - i]
        gram = p * sum(v * v for v in rows) - sum(rows) ** 2
        return result, gram

    def matrices(s):
        return [[0] * s for _ in range(s)]

    H, C = matrices(3), matrices(3)
    for i in range(3):
        left[i] = 1
        H[i][i], C[i][i] = form(left)
        for l in range(i):
            right[i], right[l] = 1, 1
            q, v = form(right)
            for x, Y in [(q, H), (v, C)]:
                t, rem = divmod(x - Y[i][i] - Y[l][l], 2)
                require(rem == 0)
                Y[i][l] = Y[l][i] = t
            right[i], right[l] = 0, 0
        left[i] = 0

    # Linear term of det(H + y C) equals trace(adj(H) C).
    d3 = tr = 0
    for i, l, n in permutations(range(3)):
        u = 1 if l == (i + 1) % 3 else -1
        d3 += u * H[0][i] * H[1][l] * H[2][n]
        tr += u * (
            C[0][i] * H[1][l] * H[2][n] + H[0][i] * C[1][l] * H[2][n] + H[0][i] * H[1][l] * C[2][n]
        )
    return H[0][0], H[0][0] * H[1][1] - H[0][1] ** 2, d3, 2 * (10 * p - 1) * A * d3 - 10 * p * tr


def coefficients(row):
    """Forward differences, expanding binomial(x,i) in powers of x."""
    degree = 25
    f = [F(0)] * (degree + 1)
    g = [1]
    for i in range(degree + 1):
        for j, b in enumerate(g):
            f[j] += F(b * row[0], factorial(i))
        row = [y - x for x, y in zip(row, row[1:])]
        g = [x - i * y for x, y in zip([0] + g, g + [0])]
    require(not any(row))
    require(all(v.denominator == 1 for v in f))
    require(f[0] > 0 and min(f) >= 0)
    return sum(v != 0 for v in f)


def cases():
    yield (0, 0, 1, 0, 1)
    for j in range(3):
        # Keep all orientations of the exceptional two entries, including
        # permutations equivalent by relabeling the endpoints or other pairs.
        for h, k in permutations(range(j + 2), 2):
            for g in [0, 1]:
                yield (j, h, k, 1, g)


def main():
    count = 0
    totals = [0] * 4
    for c in cases():
        rows = list(zip(*(table(p, *c) for p in range(5, 33))))
        cols = list(map(coefficients, rows))
        count += 1
        totals = [x + y for x, y in zip(cols, totals)]
    print(count, "configurations with relabelings")
    print("positive coefficients by test", *totals)
    print("Leading principal minors and strict trace comparisons passed for p >= 5.")


if __name__ == "__main__":
    main()
