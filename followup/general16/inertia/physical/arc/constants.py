"""Scalar sampling, radial moments and the interpolation remainders."""

from nodes import *

sys.path.insert(0, str(root.parent / "gauge"))
import sampling16 as bounds

K = [155000, 10300, 1270, 200, 42] + [17] * (last - 4)
epsilon = Q("1e-8")
inflation = Q("1e-22")


def moment_bound(L):
    # Absolute Lth radial moment of the signed kernel, including the ball term.
    assert L % 2 == 0
    a, h = kernel("R", True)
    h *= (R.pi() / a) ** 8
    beta = R(L + 8) / (2 * (len(h) + L))
    v = sum(t * factorial(7 + i) / (2 - beta) ** (8 + i) for i, t in enumerate((h * h).coeffs()))
    tail = (v * factorial(L + 7) / beta ** (8 + L)).sqrt() / 5040 / a ** (L // 2)
    return tail + ball(gamma * r) * moment(radialpoly()[2], L // 2)


def verify():
    bounds.q = center**2
    bounds.delta = width / center
    bounds.J = last
    best = bounds.costs()
    print("first five (thousandths, j)", best[:5], "higher max", max(best[5:]))
    assert all(v <= 1000 * k for (v, j), k in zip(best, K, strict=True))
    ctx.prec = 1200
    c = 2 * (R.pi() * ball(width)) ** N / factorial(N)
    shift = K[0] * (2 * c * moment_bound(N) + c * c * moment_bound(2 * N))
    series_error = 2 * N * K[0] * (R("1e-18") + 2 * R(last + 1) / unit)
    print("plane wave error", float(shift), "node approximation", float(series_error))
    assert shift + series_error < ball(epsilon)
    e = c * 2 ** (N // 2)
    assert N % 2 == 0
    extra = K[0] * (2 * e + e**2) * ball(r) * volume() * 256 / 9
    print("shifted sampling error", float(extra))
    assert extra < ball(inflation)


if __name__ == "__main__":
    assert __debug__
    verify()
    print("PASS")
