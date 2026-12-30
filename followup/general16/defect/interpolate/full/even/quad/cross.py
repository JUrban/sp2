"""Independent exact series via Jacobi products. Requires python-flint."""

from flint import fmpq as Q, fmpq_series as PS, ctx
from math import comb
from low import series

n = 18
ctx.cap = n + 4
q = PS([0, 1])
a0 = b = c = PS([1])
for k in range(1, n):
    t = q ** (2 * k)
    u = q ** (2 * k - 1)
    a0 = a0 * (1 - t) * (1 + t) ** 2
    b = b * (1 - t) * (1 + u) ** 2
    c = c * (1 - t) * (1 - u) ** 2
a0, b, c = a0**4, b**4, c**4
a = 16 * q * a0
l = (a0 / b).log()
J = c / (a0 * b) ** 2  # J times (16q)^2
h = c**2 / (a0 * b)  # h times (16q)
psi = (a + b) / c * J / h
rho = -l * psi - 2 * J / h
# Express X and Y in the original seeds.
x = psi - 2 * 16 * q * psi / h
u = rho - 2 * 16 * q * rho / h + J / (3 * h)
y = (psi + 6 * 16 * q * psi / h) / (a + b)
v = (rho + 6 * 16 * q * rho / h - J / h) / (a + b)
z = y - q * y.derivative()
w = v + y - q * v.derivative()
for lhs, rhs in zip((x, u, y, v, z, w), series(), strict=True):
    assert all(lhs[i] == Q(str(rhs[i])) for i in range(n))
print("all six series agree through degree", n - 1)

for l, j, den, div, threshold in [
    (13 * x - 9 * z, 13 * u - 9 * w, 39, 2, 60),
    (z - x, w - u, 23, 1, 900),
]:
    A = PS([0] + [l[k] for k in range(1, n)])
    B = PS([0] + [j[k] for k in range(1, n)])
    t = 16 * q
    if den == 39:
        assert all(A[k] > 0 for k in range(2, n))
        p = (2 * (1 - t) * A + (1 + t) * B) / q**2
    else:
        assert all(A[k] < 0 for k in range(2, n))
        p = ((12 * t * (1 - t) + (1 - t) ** 3) * A + 6 * t * (1 + t) * B) / q**2
    d = n if den == 23 else n - 2
    assert p.prec > d
    low = p[0] + sum(min(p[k], Q(0)) / den**k for k in range(1, d + 1))
    bern = [
        sum(p[k] * comb(i, k) / den**k / comb(d, k) for k in range(i + 1)) for i in range(d + 1)
    ]
    assert low > threshold and low <= min(bern)
    assert Q(10**8 * den**div * (n + 2) * 5**n, den**n) * 2 < 1
    print(
        "q at most 1/",
        den,
        "signed lower bound",
        low,
        "minimum Bernstein coefficient floor",
        min(bern).floor(),
    )
print("independent polynomial tests passed")
