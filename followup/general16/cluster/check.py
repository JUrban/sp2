"""Integer comparisons for near saturation in the large opposite caps."""

from math import isqrt
from itertools import product, combinations_with_replacement

keys = range(9, 17)
K = {k: k * (k + 1) // 2 for k in keys}
T = 10**10
r = {k: isqrt(K[k] * T * T) for k in keys}
err = T // 10000
assert all(6 * T < r[k] < r[k] + 1 < 12 * T for k in keys)


def allowed(k):
    return list(range(k + 4, 2 * k + 1)) + [2 * k + 2]


def quantization():
    for k, l in product(keys, repeat=2):
        for m, n in product(allowed(k), allowed(l)):
            if (k, m) != (l, n):
                # If r_k t and r_l t are near m,n, their cross product is small.
                assert abs(m * r[l] - n * r[k]) > T // 400
    print("Nonintegral levels separated")


def possible(k, l, p):
    # Signed integral contribution B and j negative terms, with sum near -M/r_l.
    # Work with units T. Multiplying by approximate square roots costs much
    # less than the rounding allowances of 1/100000 and 1/5000.
    ans = []
    for j in range(k + 1):
        for B in range(j - k, 2 * (k - j) + 1):
            C = abs(B) + max(0, 2 * (B - k + j))
            rem = (8 - C) * (k + 1) * T * T + (abs(p) * r[k] + 11 * err // 10) ** 2
            if rem < 0:
                continue
            u = r[l] * (B * T + p * r[k])
            M = (u + T * T // 2) // (T * T)
            if abs(u - M * T * T) > err * (r[l] + j * T + T // 10):
                continue
            if not j * min(allowed(l)) <= M <= j * (2 * l + 2):
                continue
            if j and (M * T - j * err) ** 2 * (k + 1) > rem * j * K[l]:
                continue
            ans.append((j, B, M))
    return ans


def integer_products():
    for p in [-1, 0, 1, 2]:
        rows = {(k, l): possible(k, l, p) for k, l in product(keys, repeat=2)}
        keep = {key: lst for key, lst in rows.items() if lst}
        if p == 0:
            assert len(keep) == 64 and all(t == [(0, 0, 0)] for t in keep.values())
        else:
            assert not any((l, k) in keep for k, l in keep)
        print(
            "Product",
            p,
            "ordered size pairs",
            len(keep),
            "two directions",
            sum((l, k) in keep for k, l in keep),
        )


def small_components():
    # Up to permutations a connected graph on three or four vertices with
    # at most as many edges as vertices has one of the following six forms.
    hits = []
    count = 0
    for k in keys:
        low = 4 * r[k] - 4 * err
        high = 4 * r[k] + 4 * err
        a = allowed(k)
        assert 4 * high * max(a) * T < 4 * low**2
        assert 2 * high * max(a) * T < 2 * low**2

        def try_weights(kind, b, g, h):
            nonlocal count
            count += 1
            s = sum(x * x for x in b)

            def det(t):
                return t**4 - s * t * t * T * T - g * t * T**3 + h * T**4

            if det(low) <= 0 <= det(high):
                hits.append((k, kind, b))

        for x, y in combinations_with_replacement(a, 2):
            try_weights("path2", (x, y), 0, 0)
            for z in a:
                try_weights("path3", (x, z, y), 0, (x * y) ** 2)
                for w in a:
                    try_weights("cycle", (x, y, z, w), 0, (x * z - y * w) ** 2)
                    try_weights("triangle and leaf", (x, y, z, w), 2 * x * y * z, (z * w) ** 2)
        for x, y, z in combinations_with_replacement(a, 3):
            try_weights("triangle", (x, y, z), 2 * x * y * z, 0)
            try_weights("star", (x, y, z), 0, 0)
    print("Determinants tested", count, "possible", hits)
    assert hits == [(11, "star", (16, 20, 20)), (16, "star", (24, 24, 32))]
    for k, _, (x, y, z) in hits:
        for i, j, h in product(range(-1, 3), repeat=3):
            v = 4 * r[k] * (i * k - x) + T * k * (y * j + z * h)
            assert abs(v) > k * T // 10
    print("Stars excluded by a leaf")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    quantization()
    integer_products()
    small_components()
