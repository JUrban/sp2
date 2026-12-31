"""Independent check by counting roots after substitution B=h*M/4-1."""

from flint import fmpq as Q, fmpq_poly as P
from longer import rows


def recheck(d, n, budget):
    u, v = map(int, d.split("/"))
    h = Q(u, v)
    k = Q(int(budget.replace(".", "")), 1000)
    A = Q(4) / h
    s = 1 / (1 + A)
    p = (A + 2) / (A + 16)
    assert (1 - s) * (1 + p) ** 2 < (n + 1) * ((2 * p - s) / 15 - s * p * p)
    assert k > 1 and 2 * s <= p
    t = (A - 1) ** 2 / (A * (A + 1))
    X = P([0, 1])
    M = (1 + X) * A
    Z = M + k * Q(207, 500)
    base = (k - 1 - X) * (M + k)
    trials = [
        (base + X * Z**2 / 16, Q(0), t),
        (base + Z**2 * (Q(t) / 16 + (X - t) / n), t, n / A - 1),
    ]

    def changes(seq, x):
        signs = [1 if f(x) > 0 else -1 for f in seq if f(x) != 0]
        return sum(a != b for a, b in zip(signs, signs[1:]))

    for f, a, b in trials:
        assert b > a and f(a) > 0 and f(b) > 0
        sturm = [f, f.derivative()]
        while sturm[-1].degree() > 0:
            z = -(sturm[-2] % sturm[-1])
            assert z
            sturm.append(z)
        assert changes(sturm, a) == changes(sturm, b)
    print("Both cubics strictly positive", d, n, budget)


if __name__ == "__main__":
    for data in rows:
        recheck(*data)
    print("PASS")
