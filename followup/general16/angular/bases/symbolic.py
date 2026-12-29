"""Independent algebra and sign checks with SymPy. No imported certificate data."""

from sympy import symbols, expand, cancel, Poly, Rational as Q, fraction

z, y, t = symbols("z y t")


def split(x):
    b = x * x / (1 + x)
    return 3 * x + b, x - 5 * b, b


def check_identities():
    q, p, b = split(z)
    r, s, c = split(y)
    assert (
        cancel(1 + q + r + p * s - 16 * b * c - (1 + 2 * z + 2 * y) ** 2 / ((1 + z) * (1 + y))) == 0
    )
    W, A, B = symbols("W A B")
    H, K = B - 3 * A, -A - 5 * B
    lhs = W**2 / 96 - (W**2 + 2 * W * H + K**2 - 16 * B**2) / 256
    rhs = 5 * (W - 3 * H / 5) ** 2 / 768 - (2 * A**2 + 2 * A * B + 3 * B**2) / 80
    assert expand(lhs - rhs) == 0
    print("Pair and aggregate identities verified.")


def sign(x, a, b):
    # Transform the reduced numerator and denominator separately.
    sizes = []
    for c in fraction(cancel(x)):
        f = Poly(c, z)
        if f.is_zero:
            continue
        if b is None:
            v = f.as_expr().subs(z, a + t)
        else:
            v = sum(k * (a + b * t) ** i * (1 + t) ** (f.degree() - i) for (i,), k in f.terms())
        h = Poly(v, t)
        assert all(u >= 0 for u in h.all_coeffs()), (a, b, f, h)
        sizes.append(f.degree())
    return sizes


def check(a, b):
    low = a < -Q(1, 4)
    far = b is None
    x = -Q(1, 4) if low else z
    r = 8 * (1 + x) / 3
    d = 1 - (1 - 2 / r) ** 2
    q, p, c = split(x)
    w = 0 if far else 15 * (1 - 3 * q / 5) / (16 * d)
    h = (x - z) * 3 / 4 + ((-Q(1, 20) - x) / 4 if a < -Q(1, 20) else 0)
    A = z - w * x
    B = w * c
    V = w * h
    M = 1 - w - 7 * z / 5
    k = (2 * M - 7 * A) / 3 + 3 * B if a < 0 else (0 if far else z**2)
    for e in [
        w,
        h,
        B,
        k,
        k + 7 * A / 3 - 3 * B,
        k + (7 * A - 2 * M) / 3 - 3 * B,
        A + 5 * B,
        5 * A + 9 * B,
    ]:
        sign(e, a, b)
    # From the frame reserve 1/16 and the remaining coefficient 7/40.
    D = w * ((h - q / 8) ** 2 / (4 * (Q(3, 10) - Q(1, 16) - Q(1, 16))) + p * p / 16)
    R = 15 * (w - 1) / 8 + Q(15, 16) - w**2 * d - 9 * w * q / 8 + V * (-9 * q - w * d) + 3 * z - D
    L = (2 * A**2 + 2 * A * B + 3 * B**2) / 80 + k**2 / 128 + V**2 / 8
    alpha = Q(1, 4) + Q(4, 25)
    L += alpha * (D - M / (288 * alpha)) ** 2
    target = Q(9, 100) if low else (-11 * z / 200 if a < 0 else z / 40)
    v = sign(R - (z if far else z**2) / 4, a, b)
    g = sign(target * R - L, a, b)
    print("Interval", a, b, "degrees for radial cost and slack", v, g, flush=True)


if __name__ == "__main__":
    check_identities()
    endpoints = [-Q(51, 100), -Q(1, 4), -Q(1, 20), 0, Q(1, 2), None]
    for pair in zip(endpoints, endpoints[1:]):
        check(*pair)
    print("PASS")
