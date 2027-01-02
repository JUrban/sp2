"""Small exact checks for ground.tex. No floating point or external packages."""

from fractions import Fraction as F
from itertools import product


def g(z):
    return max(0, z) ** 2 - max(0, z - 2) ** 2


def clip(z):
    return min(2, max(0, z))


def square():
    grid = [F(i, 8) for i in range(9)]
    test = [F(i, 6) for i in range(-12, 14)]
    count = 0
    for theta1, theta2, r, r2 in product(grid, grid, test, test):
        a, a2 = 1 + theta1, 1 + theta2
        sig = r / a
        dr, da = r2 - r, a2 - a
        lin = 2 * sig * dr - sig * sig * da
        rem = (dr - sig * da) ** 2 / a2
        assert rem >= 0
        assert r2 * r2 / a2 - r * r / a == lin + rem
        assert da * da / a2 <= theta2 / 2 + theta1
        assert (r - r2) ** 2 <= 3 * r * r + F(3, 2) * r2 * r2
        count += 1
    print(count, "changes of squared field and bounds OK")
    for h in grid:
        s = h / 10
        assert (1 + s) * (2 - s) >= 2


def weights():
    for i, j in product(range(-31, 82), range(41)):
        z, a = F(i, 15), F(j, 40)
        w = clip(z)
        assert w * w <= g(z) == 2 * z * w - w * w
        assert 2 * z * w * a - (w * a) ** 2 >= a * g(z)
        assert 2 * z * 2 * a - (2 * a) ** 2 <= g(z)
    print("amplitude clipping and rescaling OK")


def finite():
    # A finite rectangular array for the algebra of the integrated derivative.
    # Columns of U play the role of translates of b, and H is the bump.
    U = [[F(((i + 1) * (j + 1)) % 17 - 8, 4) for j in range(5)] for i in range(7)]
    H = [
        [F((i + 3 * j) % 7, 7) if i % 5 == j else 0 for j in range(5)] for i in range(7)
    ]
    t = F(53, 12)

    def cost(s):
        R = [sum(row[j] * s[j] for j in s) - F(1) for row in U]
        A = [F(1) + sum(row[j] for j in s) for row in H]
        E = sum(x**2 - 2 * x for x in s.values()) + t / 16 * sum(
            r**2 / a for r, a in zip(R, A)
        )
        return R, A, E

    x = {0: F(3, 4), 1: F(5, 4), 3: F(0), 4: F(1)}
    r, a, old = cost(x)
    sig = [v / q for v, q in zip(r, a)]
    u = [sum(z * row[j] for row, z in zip(U, sig)) / 16 for j in range(5)]

    def linear(s):
        return sum(
            w * w
            - 2 * (1 - t * u[j]) * w
            - t / 16 * sum(z * z * row[j] for row, z in zip(H, sig))
            for j, w in s.items()
        )

    for selected in product([False, True], repeat=5):
        y = {j: clip(1 - t * u[j]) for j, v in enumerate(selected) if v}
        r2, a2, new = cost(y)
        remainder = (
            t / 16 * sum((rv - sv * av) ** 2 / av for rv, sv, av in zip(r2, sig, a2))
        )
        assert isinstance(new, F) and isinstance(remainder, F)
        assert new - old == linear(y) - linear(x) + remainder
    print("integrated score and finite edit remainder OK")


if __name__ == "__main__":
    square()
    weights()
    finite()
