"""Independent exact determinant comparisons in masses, squaring radicals."""

from math import isqrt, ceil
from fractions import Fraction as R


# Evaluate direct (unreduced) effective exponent and all witness dimensions.
def make_budget(a, m, upgrade):
    best = 0
    for t in range(9):

        def span(j):
            if j > t:
                return 0
            c = ceil(R(m, 2**j))
            if upgrade and j == 0:
                c += 1
            base = R(256, a * 2**t)
            return base * min(R(3, 2) ** (t - j), R(2 ** (t - j), c))

        b0, b1, b2 = map(span, range(3))
        if a == 1 and t == 0:
            best = max(best, b0)
            continue
        prices = (R(1, 2), 1, 2, 4)
        for u in prices:
            for v in prices:
                if v < u:
                    continue
                mass = R(4 - (a == 1), 8) / u + R(t, 4) / v
                caps = [b0]
                if u <= 2:
                    caps.append(max(b1 + 2 * u, 4 * u))
                if v <= 2:
                    caps.append(max(b2 + 2 * u + 2 * v, 4 * v))
                best = max(best, min(caps) + mass)
    return best


def main():
    lookup = {}
    count = 0
    for n in range(2, 563):
        if not n % 4:
            continue
        odd = n // 2 if n % 2 == 0 else n
        for a in (1, 2, 4, 8, 16, 32):
            d = n * a * a
            if d % 4 not in (0, 1):
                continue
            m = next(j for j in range(1, 17) if j * j * d >= 256)
            key = (a, m, d in [8, 17, 65])
            if key not in lookup:
                lookup[key] = make_budget(*key)
            c = lookup[key]
            if c * c < 121 * n:
                continue
            assert c * c * 257 <= n * 65536
            for z in range(1, 1 + isqrt(odd)):
                if odd % (z * z):
                    continue
                # (16-c/sqrt n) (c/sqrt n) sqrt(odd)/z > 7.9
                # n/odd=1 or 2. Compare 16c with c^2/sqrt n+7.9 z sqrt(n/odd).
                p = (16 * c) ** 2
                t = c**2 / n
                h = R(79 * z, 10) ** 2 * R(n, odd)
                assert p - t - h > 0 and (p - t - h) ** 2 > 4 * t * h
                count += 1
    assert R(256, 64) + R(19, 4) < 11
    print(count, "exact radical checks with full effective exponents")
    # At determinant 8 the maximum is two D6 and one D4.
    assert 8 * (144 + 32) ** 2 < 32**2 * 255
    assert 17 * (90 + 32) ** 2 < 32**2 * 255 and 65 * (30 + 32) ** 2 < 32**2 * 255
    # (19/79)(16-256/sqrt(257))>1/144.
    assert 257 * (16 - R(79, 19 * 144)) ** 2 > 256**2
    assert R(141422, 100000) ** 2 > 2
    assert R(307921, 100000) ** 2 * 27 > 256
    assert R(141422 + 307921, 100000) < R(4494, 1000)
    print("density and angle constants passed")


if __name__ == "__main__":
    main()
