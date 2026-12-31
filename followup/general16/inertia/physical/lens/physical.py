"""Spatial majorants on the whole half-line, via sums of translated gauges."""

from common import (
    A,
    B,
    C,
    Q,
    R,
    Poly,
    ball,
    comb,
    ctx,
    factorial,
    field,
    kernel,
    profile,
    r,
    source,
)

# Bins are half-open in physical distance. Supports of radius one are open.
config = {
    "R": (256, 24),
    "E": (256, 13),
    "upper": (512, 13),
    "lower": (512, 13),
}


def radius_bound(p):
    c = p.coeffs()
    return c[0] + sum(map(abs, c[1:])) if c else R(0)


def check_profile():
    p = profile()
    for i in range(32):
        assert radius_bound(p.derivative()(Poly([R(2 * i + 1) / 64, R(1) / 64]))) < 0
    assert p(1) > 225 and p(0) == 7384
    print("decreasing profile, value at 1", float(p(1)))


def tail(a, p, T):
    # At most (n+2)^16 sites in the annulus [n,n+1).
    n = p.degree()
    y = a * T**2
    assert y > n
    first = (
        (-y).exp() * sum(abs(x) * y**j for j, x in enumerate(p.coeffs())) * (T + 2) ** 16 / ball(r)
    )
    ratio = (R(T + 3) / (T + 2)) ** 16 * (R(T + 1) / T) ** (2 * n) * (-a * (2 * T + 1)).exp()
    assert ratio < R("0.5")
    return 2 * first


def bins(name, N, T):
    a, p = kernel(name, True)
    P = profile()
    for i in range(N * T):
        top = a * (2 * i * i + 2 * i + 1) / (2 * N * N)
        rad = a * (2 * i + 1) / (2 * N * N)
        g = p(Poly([top, rad]))
        if name == "upper" and i < N:
            # exp(z) >= 1 + z + z^2/2 + z^3/6, p >= 0
            inc = Poly([1, rad, rad**2 / 2, rad**3 / 6])
            g -= P(Poly([top / a, rad / a])) * (ball(r) * top.exp()) * inc
        if name == "lower":
            g = -g
        if name == "E":
            g[0] = abs(g[0])
        cap = radius_bound(g)
        if not cap <= 0:
            yield i, cap.upper() * (rad - top).exp() / ball(r)


def allowance(name):
    t = field(name)(0)
    return dict(R=C + t, E=B - abs(t), upper=A + t, lower=A - t)[name]


def h_coeff():
    # c integral_t^1 (u-t)(1-u^2)^(13/2) du >= (1-t)^(17/2) P(1-t), 0<=t<=1.
    v = Q("0.414")
    c = Q("1.519")
    a = [Q(comb(6, i) * (-1) ** i * 2 ** (6 - i)) for i in range(7)]
    f = [(1 + v) * u - v * w for u, w in zip(a + [0], [0] + a)]
    return [c * x * 4 / ((2 * i + 15) * (2 * i + 17)) for i, x in enumerate(f)]


def amount(i, N, j, P):
    if j < 0:
        assert j == -1
        return R(int(i < N))
    if j == 0:
        return R(max(0, 2 * N * N - (i + 1) ** 2)) / (2 * N * N)
    if i == 0 or abs(25 * i - N * j) > 2 * N * 25:
        return R(0)

    # t has no interior maximum. h is decreasing and nonnegative.
    def t(k):
        return Q(k * k * 625 + (j * j - 1250) * N * N, 50 * k * N * j)

    z = max(t(i), t(i + 1))
    if z >= 1:
        return R(0)
    if z < 0:
        H = ball(max(-z, Q("1.519") / 15 - z / 2))
    else:
        y = ball(1 - z)
        H = (P(y) * y**8) * y.sqrt()
        assert H > 0
    return H * i * j / (25 * N)


def verify(weights):
    ctx.prec = 620
    check_profile()
    assert ball(Q("1.519")) < R(4**7 * factorial(7) ** 2) / factorial(14) / R.pi()
    assert Q("1.414") ** 2 < 2
    P = Poly(list(map(ball, h_coeff())))
    for name, (N, T) in config.items():
        w = {int(j): ball(value) for j, value in weights[name].items()}
        assert all(v >= 0 for v in w.values())
        count = 0
        for i, b in bins(name, N, T):
            h = sum(v * amount(i, N, j, P) for j, v in w.items())
            assert h > b, (name, i, h, b)
            count += 1
        a, p = kernel(name, True)
        s = tail(a, p, T)
        assert s < R("1e-40")
        total = sum(w.values()) + s
        allowed = allowance(name)
        print(
            name,
            "positive bins",
            count,
            "of",
            N * T,
            "tail",
            float(s),
            "bound",
            float(total),
            "budget",
            float(allowed),
            flush=True,
        )
        assert total < allowed


if __name__ == "__main__":
    import json

    assert __debug__
    verify(json.loads((source / "weights.json").read_text()))
