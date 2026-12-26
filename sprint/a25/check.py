"""Exact scalar checks for the accompanying audit. No numerical quadrature."""
from fractions import Fraction as Q
from math import factorial

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def exp_lower(x, n):
    return sum(Q(x) ** j / factorial(j) for j in range(n + 1))


def atan_sum(d, n):
    return sum(Q((-1) ** j, (2 * j + 1) * d ** (2 * j + 1))
               for j in range(n + 1))


# Machin's identity, alternating sums, and the positive exponential series.
lo, hi = Q("3.141"), Q("3.142")
assert lo < 16 * atan_sum(5, 3) - 4 * atan_sum(239, 0)
assert hi > 16 * atan_sum(5, 2) - 4 * atan_sum(239, 1)
assert Q("2.7") < exp_lower(1, 5)
assert exp_lower(1, 2) + Q(1, 6) / (1 - Q(1, 4)) < 3
assert exp_lower(3, 3) > 10
p_min, p_max, T_max = 2 / hi, 2 / lo, hi / 2
chi_min, chi_max = lo ** 2 / 12, hi ** 2 / 12
M = 10 ** 24
sqrt_M = 10 ** 12
assert sqrt_M ** 2 == M
eps = Q(1, 10 ** 8)  # M^(-1/3)
assert eps ** 3 == Q(1, M)

# Strip and descent
assert 2 + 3 * T_max < 7
radius = Q(2, 5)
for magnitude, bounds in [(3, [8, 38, 300]), (7, [18, 88])]:
    for j, bound in enumerate(bounds, 1):
        assert magnitude * factorial(j) / radius ** j <= bound
assert 6 * 7 / radius ** 3 + 24 * 3 / radius ** 4 < 4000
assert lo ** 2 / 6 > 1 and hi ** 2 / 6 < 2 and hi ** 2 < 10
assert (sum(Q(10 ** j, factorial(2 * j)) for j in range(4))
        + Q(10 ** 4, factorial(8)) / (1 - Q(1, 9))) < 12
assert min(p_min / 25, lo / (2 * 12 ** 2)) > Q(1, 100)
assert 1 / (1 - hi ** 2 / 128) < Q(6, 5)
assert Q(2, 3) / (100 * Q(6, 5)) > Q(1, 200)
assert lo ** 3 / 6 > 5 and 2 * lo / 3 > 2
assert min(Q(5, 11), Q(2, 5)) >= Q("0.4")
assert Q("0.4") / 200 == Q(1, 500)

# Saddle: descent, two tails and the fourth-order Taylor error
assert chi_max < Q(".823")
assert Q(1, 1000) - 19 * chi_max * eps >= Q(1, 2000)
assert p_min - Q(".038") > Q(".59")
assert Q(".4") * Q(".59") / 2 - 19 * chi_max * eps > Q(".1")
assert Q(4000, 24) < 167 and 10 * hi < 6 ** 2
assert 20 + 6 * (5 + 167 * 75) < 80000
assert 80000 * eps == Q(".0008")
# Exact tail uses exp(-z) <= 2/z^2. The Gaussian tail retains exp(-.1 U^2)<1.
N = 10 ** 16
U = Q(".001") / eps
assert N ** 3 == M ** 2 and U == 10 ** 5
assert 2 * 10 ** 8 * 2 / (Q(".000001") * N / 2000) ** 2 < Q(".0001")
assert 10 / U <= Q(".0001")
assert (38 * chi_max + 388) / 2 <= 220
lam = Q("1e-5")
delta = 4000 * lam + 300 * chi_max * lam ** 2
assert chi_min - (delta + 38 * chi_max * lam) / 2 >= Q(".80")
assert chi_max + (delta + 38 * chi_max * lam) / 2 <= Q(".85")
assert 2 * chi_min > delta and (2 * chi_max + delta) / 6 <= Q(".29")
assert chi_max * (T_max + 38 * lam) < Q("1.31")
assert Q(388, 6) < 65 and 65 ** 2 < Q(".003") ** 2 * M * lam ** 3
for a, b, c in [(Q(".80"), Q("1.31"), Q(".29")), (Q(".1"), 0, Q(".003"))]:
    assert 1 - b ** 2 / (4 * a) - 15 * c ** 2 / (16 * a ** 3) >= Q(".3")
assert Q(".3") ** 2 * lo / 220 > Q(".03") ** 2
assert (Q(".03") - Q(".001")) / (2 * hi) > Q(".001")

# Cubic sine and arbitrary interval endpoints
r = Q("1.732")
assert r ** 2 < 3 and hi / 3 < Q("1.45")
c, d = Q("1.3"), Q("1.54")
for x, upper in [(Q("1.5"), ".4055"), (c, ".2624"), (d, ".432")]:
    assert x < exp_lower(Q(upper), 6)
assert Q(".4055") + 3 / (2 * lo) < Q(".884")
assert 3 * d - d ** 3 < 1 and d < r
assert Q(".432") + 2 / (3 * r * lo) < Q(".56")
assert Q(".2624") + 2 / (3 * lo * c * (c ** 2 - 1)) + 1 / (3 * r * lo) < Q(".562")
assert Q(".884") + Q(".562") < Q("1.45")

# Dilation average: F approximation, central error, half Gaussian
L, Y = 200, Q("1e-6")  # Y denotes the maximum of m^(-1/4)
assert M * Y ** 4 == 1 and M ** 5 == (10 ** 10) ** 12
assert Q(4, 3) / (1 - Q("1e-10")) < 4
assert 1 - Q(1, M) >= Q(4, 5)
assert 3 * 5 ** 7 * factorial(7) * Q("1e-10") < 1
assert 3 * 4 / (1 - 4 * Y) + 1 + 4 < 20
assert 2 * hi < Q("2.51") ** 2 and Q("2.51") + 20 * Y < 3
assert 3 * (Q(L ** 3, 3 * sqrt_M) + L ** 2 + Q(L ** 4, 2)) < 2 * L ** 4
assert 20 * L * Y + Q(2 * L ** 3 + 2 * L ** 4, sqrt_M) < Q(".008")
assert Q(4, L ** 3) < Q(".0001")
# Two integrations by parts, tail > .1
assert (1 - Q(2, sqrt_M)) ** -2 < Q("1.01")
assert 5 * Q("1.01") < 6 and Q(6, L) == Q(".03")
assert Q(8, 10) > hi / 4 and 2 ** 6 > 9  # tanh(pi) > .8
assert lo ** 2 / (6 + 4 * lo ** 2) >= Q(1, 5)
assert 5 * 4 * 100 == 2000
assert Q(6000, sqrt_M) + Q(16, M) < Q(".0001")
# Curvature, layer integration and short cubic approximation
assert 1 - hi ** 2 / 600 > Q(".98")
assert lo ** 2 / (6 + lo ** 2 / 100) >= Q("1.6")
assert hi ** 2 / 3 < 4
assert Q(".99") * Q("1.6") * Q(".98") - Q(".04") > 1
assert 8 * (1 + Q(2, M)) < 9 and M == 1000 ** 8
assert L * Y < 1
assert 1 / ((1 - hi ** 2 / 96) * (1 - hi ** 2 / 32)) < 3
assert 48 * (T_max + Q(1, 5)) / (1 - 4 * Y ** 2) < 200
assert 2 * (Y ** 2 / 2 + 2 * Y + 40 * Y) < Q(".0001")
assert Q(".008") + 3 * Q(".0001") + Q(".03") + Q(".009") + Q("1.45") * 2 / M < Q(".05")
assert (lo / 2 - Q("1.45") - Q(".05")) * Q("2.7") / hi > Q(".01")
assert (1 - hi / 4) ** 2 / 2 > Q(".02")
assert Q(3 * 2 * 100 ** 2, M) < Q(".001")

# Normalization, dual envelope, reconstruction, one-sided gap
assert 3 ** 2 < 4 * lo
assert 4 / Q(".009") < 500  # log 2 < 1
assert 1000 * (4 + 500) + 500 < sqrt_M
assert 504 + 3 ** 15 < M
d = Q("1e-11")
assert Q(24 * 3, M) < d ** 2 and Q(16 * 100 * 3, 10 ** 100) < Q("1e-96")
assert 4 * d < Q(3, 4) and 8 - Q(88 * 64, 6) * d > 7
assert 4 * p_max + 19 * 16 * d < Q("2.6")
assert 2 * (p_max + Q("2.6") * d) < 4 - Q("2.6")
assert (3 * Q(".81") - 1) ** 2 > 2
assert Q(2, M ** 2) + Q(1, M ** 4) < 1 and Q(".81") + Q(2, M) < 1
print("All scalar checks passed for m >= 10^24.")

# Supplementary finite slit and spherical-code constants
N, a = 2 * M, Q("1e-9")
assert (1 + 2 * Q(".87")) ** 2 * (1 - Q(".93") ** 2) > 1
assert 4 * a * (1 - Q(".93") ** 2) - Q(4, N) > a / 2
assert 27000 / (N ** 2 * a) < (a / 50) ** 3
assert exp_lower("20.1", 70) > 1 / (2 * a)
assert 2 * a * (1 + 2 * a + Q("20.1")) < Q("4.3e-8")
assert 3 + (N + 1) * Q("4.3e-8") < M * Q("1e-7")
assert 1 - Q(".3183") / 4 < Q(".93")
assert 40002 < M * (Q(".0002") - Q("1e-7"))
assert 512 * 4 < 7 ** 4 and 7 * (40 * M + 3) + 2 < M ** 2

pi0, pi1 = Q("3.14159265358"), Q("3.14159265360")
assert pi0 < 16 * atan_sum(5, 7) - 4 * atan_sum(239, 2)
assert pi1 > 16 * atan_sum(5, 8) - 4 * atan_sum(239, 3)


def cosh_bound(x, upper):
    total = sum(x ** (2 * j) / factorial(2 * j) for j in range(35))
    if upper:
        ratio = x ** 2 / (71 * 72)
        assert 0 < ratio < 1
        total += x ** 70 / factorial(70) / (1 - ratio)
    return total


def slit_bounds(y):
    return (pi0 * Q(".318") / (2 * cosh_bound(y * pi1, True) ** 2),
            pi1 * Q(".318") / (2 * cosh_bound(y * pi0, False) ** 2))


b, rho = Q("2e-10"), Q("1.415e-5")
assert slit_bounds(Q("3.7"))[1] < b < rho ** 2
assert (1 - b) * 2 / pi1 > Q(".6366")
assert Q(".5") + 74 * rho < 1 and 20061 * rho < 1
assert 1 + 19 * p_max < 14 and 14 * rho < 100
assert lo / 2 - 38 * rho > 1
assert Q(".5") < lo * Q(".99") / 6 and hi / (6 * Q(".99")) < Q(".55")
assert Q(".55") + Q("1.01") < 2 and Q(16 * 3 * 8, 9) < 7 ** 2
assert -Q("1.5") + 44 * Q("1.5") ** 2 * b + Q("1.01") < 0
assert (Q(".4") * (p_min - Q(".038")) - 4154 * b) / 2 > Q(".1")
assert (388 + 38 * Q(".823") + (38 * Q("2.02") + 1240) * rho) / 2 < 220
assert 388 + Q(".036") + 36000 * rho < 400
# log 10 > 9/4 by exp(9/4) < 2.72^2 * 4/3
assert exp_lower(1, 5) + Q(1, 720) / (1 - Q(1, 7)) < Q("2.72")
assert Q("2.72") ** 2 * Q(4, 3) < 10 and 54 / b == Q("2.7e11")
ell = Q("1e-9")
assert ell ** 5 * M ** 2 > 1 and 510000 ** 2 < Q("2.7e11")
assert 21 * ell + 30 * ell ** 2 + Q(6700, 510000) < Q(".014")
assert 8 * ell ** 3 / Q("5e-10") ** 2 < Q(".0001")
assert 10 * ell / Q(".001") < Q(".0001")
assert 4 * 2 * hi * 2 / (Q(".13") ** 2 * M) < Q(".0001")
assert lo / 220 > Q(".119") ** 2
assert (Q(".119") - Q(".02")) / (2 * hi * (1 + 2 * b)) > Q(".01")
assert Q(".99") / b > 14 and 3 ** 16 + 4 < sqrt_M
assert 3 + M * sqrt_M < M ** 2

assert exp_lower(".693148", 9) > 2
for y, power, root, bits in [
        ("4.0222", 29, "4.60e-6", "1.5239e-11"),
        ("4.2943", 31, "1.96e-6", "2.7579e-12")]:
    y = Q(y)
    ratio = y - 1 / (4 * y)
    lower, upper = slit_bounds(y)
    if power == 29:
        assert ratio > Q("3.96")
        assert Q("2.11357e-11") < lower < upper < Q("2.11358e-11")
    else:
        assert ratio > 2 and (ratio - 2) ** 2 > 5
    assert (10 ** power // 2) ** 2 * lower ** 5 > (power * 3) ** 2
    assert upper < Q(root) ** 2
    assert (1 - 100 * Q(root)) * lower / (2 * Q(".693148")) > Q(bits)
print("Finite slit supplement passed at n >= 10^29 and variant at n >= 10^31.")
