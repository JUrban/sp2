"""Odd-denominator determinant elimination with rational lower bounds."""

from fractions import Fraction as Q
from math import isqrt, prod

target = Q(4095, 256)
T = 10**6


def parameters(delta):
    a = 1
    while delta % (4 * a * a) == 0:
        a *= 2
    e = Q(1) if delta % (2 * a * a) else Q(708, 1000)
    v = Q(isqrt(T * T * delta), T)
    m = 1 + isqrt(255 // delta)
    p = m if m & (m - 1) else max(3, m + 1)
    assert p == next(t for t in range(m, m + 4) if any(t % j == 0 for j in range(3, t + 1, 2)))
    return a, e, v, m, p


def compare(delta):
    a, e, v, m, p = parameters(delta)
    f = target - 3 * e
    assert f > Q(1299, 100)
    for i in range(3):
        if f * v * m >= 256:
            return i
        if f * v * p > 256:
            f = max(f, target - 3 * a * e / (v * f - Q(256, p)))
    return 3


def root_types(b):
    for j in range(1, b):
        yield "A" + str(j), j, j * (j + 1), j + 1
    for j in range(4, b + 1):
        if j == 5 and b < 6:
            continue
        yield "D" + str(j), j, 2 * j * (j - 1), 4
    if b >= 7:
        yield "E6", 6, 72, 3
    assert b <= 8


def systems(choices, rank=16):
    yield ()
    for i, item in enumerate(choices):
        if item[1] <= rank:
            for tail in systems(choices[i:], rank - item[1]):
                yield (item,) + tail


def roots(delta):
    a, e, v, m, p = parameters(delta)
    b = int(256 / ((target - 3 * e) * v))
    minimum = 1 + isqrt(32**2 * 255 // delta) - 32
    assert (minimum + 31) ** 2 * delta < 32**2 * 255
    hits = []
    top = 0
    for types in systems(list(root_types(b))):
        count = sum(t[2] for t in types)
        top = max(top, count)
        if count < minimum:
            continue
        assert sum(t[1] for t in types) == 16
        det = prod(t[3] for t in types)
        assert det % delta
        hits.append(("+".join(t[0] for t in types), count, det))
    print(delta, b, minimum, top, sorted(hits))
    return len(hits)


def main():
    groups = [[] for _ in range(4)]
    for delta in range(1, 400):
        if delta % 4 >= 2:
            continue
        groups[compare(delta)].append(delta)
    print("counts", list(map(len, groups)))
    print("second pass rejects", groups[2])
    print("remaining", groups[3])
    powers = {4**j for j in range(5)}
    print("det b min-roots max-roots full-rank-hits")
    n = sum(roots(d) for d in groups[3] if d not in powers)
    assert n == 6
    assert powers <= set(groups[3])
    print("only powers of four", sorted(powers))


if __name__ == "__main__":
    main()
