"""Independent fixed mesh with different order of parameters and rounding.
The table uses the alternative calculation from ../field/repeat.py with
the determinant-12 enhancement.
This version uses rational upper bounds by integer square comparisons.
"""

from fractions import Fraction as R
from math import ceil
from functools import cache
from itertools import product

limit = R(15999, 1000)
grid = 100
unit = 10**6


def over(a, b):
    # Smallest k/unit at least sqrt(a/b).
    a *= unit**2
    i, j = 0, 1
    while j * j * b < a:
        j *= 2
    while j - i > 1:
        k = (i + j) // 2
        if k * k * b >= a:
            j = k
        else:
            i = k
    return R(j, unit)


@cache
def raw(a, k, l, m):
    ans = 0
    for t in range(9):

        def span(s, c):
            if t < s:
                return 0
            return R(256, a * 2**t) * min(R(3, 2) ** (t - s), R(2 ** (t - s), c))

        B0, B1, B2 = span(0, k), span(1, l), span(2, m)
        if t == 0 and a == 1:
            ans = max(ans, B0)
            continue
        for i, j in product((1, 2, 4, 8), repeat=2):
            if j < i:
                continue
            Rj = R(4 - (a == 1), 4 * i) + R(t, 2 * j)
            K = [B0]
            if i < 8:
                K.append(max(2 * i, B1 + i))
            if j < 8:
                K.append(max(2 * j, B2 + i + j))
            ans = max(ans, min(K) + Rj)
    return ans


@cache
def integer(n, cut=False):
    v = R(35, 4)  # powers >=64
    for a in (1, 2, 4, 8, 16, 32):
        d = n * a * a
        if d % 4 not in (0, 1) or (cut and a == 1):
            continue

        def k(j):
            return next(i for i in range(1, 17) if i * i * d * 4**j >= 256)

        v = max(v, raw(a, k(0) + (d in (8, 12, 17, 29, 32, 33, 36, 37, 40, 65)), k(1), k(2)))
    return over(v.numerator**2, v.denominator**2 * n)


def entries():
    # Build triples directly from all cubefree anisotropic
    # primary supports of rank one or two. Include the bulk n=261.
    for h in range(1, 563, 2):
        if any(h % (v**3) == 0 for v in range(2, h)):
            continue
        for u in range(1, 564 // h + 1, 2):
            for step in (1, 2):
                n = h * u * step
                if n < 2 or n > 562:
                    continue
                a = max(R(23, 2), limit - over(4494**2, 10**6 * u))
                b = min(R(159, 10), integer(n, n == 9 and h == 9))
                if b > a:
                    yield n, h, u, a, b


def test():
    count = [0, 0, 0, 0]
    exceptional = set()
    for n, h, u, a, b in entries():
        count[0] += 1
        A = over(4, n)
        C = over(4 * h, n * n)
        for k in [None] + list(range(3, 62, 2)):
            count[1] += 1
            r = R(k - 1, k) if k and k < 61 else 1
            cutoff = 3 if not k else R(7, 5)
            if k is None:
                z = 0
            elif k == 61:
                z = over(1043**2, 16 * 61**2 * n)
            else:
                z = integer(n * k * k)
            # Do a cruder screening without concavity before the mesh.
            if (limit - b) * (a - z - A * r / 2) > C * cutoff:
                continue
            assert k and k != 61
            if (n, h, k) in [(5, 5, 3), (5, 5, 9)]:
                exceptional.add(k)
                continue
            hprime = 1
            prime = all(k % v for v in range(2, k))
            if prime:
                while h % (hprime * k) == 0:
                    hprime *= k
            first = C * cutoff
            if prime:
                first = min(first, R(2 * hprime, n) * r, over(196 * hprime, 25 * n * n))
            for j in range(int(grid * a), ceil(grid * b)):
                count[2] += 1
                low = R(j, grid)
                d = limit - R(j + 1, grid)
                x = low - A * r / 2 - first / d
                if x > z:
                    continue
                assert prime, (n, h, k, x, z)
                count[3] += 1
                # Check that any budget not using this group must exceed
                # its capacity, for both kinds of intersection.
                U = hprime * (R(1, grid) + A * r / 2 + first / d)
                for rank in range(12):
                    if rank and low - z <= A * r * (1 + 2 ** (rank - 1)) / 2:
                        continue
                    U = min(U, hprime * A * r / 2**rank)
                assert U < d
                Z = max(
                    [integer(n * (k * m) ** 2) for m in range(3, 60, 2)]
                    + [over(1043**2, 16 * n * (61 * k) ** 2)]
                )
                g = x - A / (2 * k)
                assert (d - U) * g * k > 3 * C, (n, h, k, j)
                assert (d - U) * (g - Z) * k > C * R(7, 5), (n, h, k, j)
    assert exceptional == {3, 9}
    print("intervals layers cells second", *count)


def nine():
    # The n=h=5 cases on a slightly wider interval and fixed mesh.
    A = R(895, 1000)
    top = R(1555, 100)
    assert top > integer(5)
    for k in (3, 9):
        r = R(k - 1, k)
        coeff = R(2, 5) * (1 if k == 9 else r)
        for i in range(1150, 1555):
            d = limit - R(i + 1, 100)
            x = R(i, 100) - r * A / 2 - coeff / d
            if x > integer(5 * k * k):
                continue
            assert d > R(254, 100)
            if k == 3:
                x -= A / 6 + A / (d - r * A)
                assert x > over(1043**2, 16 * 5 * 15**2)
            v = d - R(8, 3) * A
            assert v > 0 and (x - A / 18 - over(1043**2, 16 * 5 * 27**2)) * v > A / 3
    print("two branches at five passed")


if __name__ == "__main__":
    test()
    nine()
