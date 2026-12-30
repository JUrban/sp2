"""Independent check of tangent credits and of first variation coefficients."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import interpolate as b
from interpolate import a, Q, w, price, comb, lru_cache

alpha = Q(1198463300750183, 2280960000000000)
beta = Q(1392713655769, 3240000000000)
gamma = Q(1171, 1600)


def derivative(fn, degree):
    x = fn(Q(0))
    return sum(
        Q((-1) ** (j + 1) * comb(degree, j), j) * (fn(Q(j)) - x) for j in range(1, degree + 1)
    )


@lru_cache(None)
def series():
    # Forward differences at zero in the chord variable.
    V = [derivative(lambda t: a.kernel(t, Q(0), Q(d)), 10) for d in range(8)]
    C = []
    while V:
        C.append(V[0])
        V = [u - t for t, u in zip(V, V[1:])]
    return C


@lru_cache(None)
def dx(d):
    v = Q(0)
    for k, c in reversed(list(enumerate(series()))):
        v = c + (d - k) * v / (k + 1)
    return v


def rate(i, d):
    return -(Q(1, 2) + 2 * (i % 2)) * price(d) - dx(d)


def wedge(i, x, y, u):
    d = 6 + 2 * i + 2 * u if i < 3 else 12 + (4 + 4 * (x + y)) * u
    L = (1 - x) * (1 - y)
    return (1 + x / 2) ** 3 * (1 + y / 2) ** 3 * (
        L ** (2 + 2 * (i % 2)) * price(d) - (x + y) * L**30 * rate(i, d)
    ) - a.kernel(x, y, d)


def add(x, y, z):
    return ((1 - x) * (1 - y)) ** 8 * (
        z * (1 - z) * (beta * (1 - z) ** 10 + gamma * z**10) + alpha * (x + y) * z**10
    )


@lru_cache(None)
def cyc(t, s, u):
    if not t:
        return sum((-1) ** (j + 1) * comb(34, j) * cyc(Q(j, 33), s, u) for j in range(1, 35))
    if not s:
        return sum((-1) ** (j + 1) * comb(25, j) * cyc(t, Q(j, 24), u) for j in range(1, 26))
    x, y, z = 1 - t, 1 - t * s, 1 - t * s * u

    def term(v, r, h):
        return (
            w(v) * w(r) * a.kernel(v, r, 4 + 2 * h) + (1 - h) ** 4 * a.q(v) * a.q(r) + add(v, r, h)
        )

    return -(term(x, y, z) + term(z, x, y) + term(y, z, x)) * (1 + z / 2) ** 3 / (w(x) * w(y))


def slopes():
    assert min(alpha, beta, gamma) > 0
    assert rate(0, Q(6)) == alpha
    assert beta == -(2 * dx(Q(4)) + 7 + 2 * derivative(lambda x: price(4 + x), 7) - Q(203, 25))
    assert gamma == 2 * derivative(lambda x: price(6 + x), 7) - Q(11, 25)
    diag = 280 * 3 - 2 * dx(Q(0))
    direct = Q(0)
    retained = diag / 2 + 140 * beta
    counts = [1024, 1710, 1024, 280, 1]
    for d, n in zip([6, 8, 10, 12, 16], counts):
        direct += n * Q(d, 4) * derivative(lambda t: price(d + t), 7)
        retained -= n * dx(Q(d))
    cost = 36 * (2 * derivative(lambda t: price(6 + t), 7) - gamma)
    assert direct == 315
    assert direct - retained == -Q(2884, 5)
    assert cost == Q(396, 25)
    print("B", direct, "minus", retained, "I", cost, "upper", direct - retained + Q(320, 9) * cost)
    print("dilation per contact", 4 * direct, "minus", 4 * retained)


def check():
    b.check()
    slopes()
    for i in range(4):
        a.show((7,), lambda t: rate(i, 6 + 2 * i + (12 if i == 3 else 2) * t), f"rate {i}")
        n = 34 if i < 3 else 41
        a.show((n, n, 7), lambda x, y, u: wedge(i, x, y, u), f"chord {i}")
    a.show((33, 24, 15), cyc, "cyclic credit")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
