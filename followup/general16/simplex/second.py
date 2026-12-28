"""Independent check by extrema of a convex quadratic on a box with a sum constraint."""

from fractions import Fraction as Q
from itertools import product
from math import comb

if not __debug__:
    raise RuntimeError("Enable assertions")
low = (10000, 15892, 19992, 21242, 23992, 24992, 28092, 30992, 36792)
high = (10008, 16108, 20018, 21258, 24008, 25008, 28408, 31208, 40008)
boxes = [(20000 - b, 20002 - a) for a, b in zip(low, high)]
# Energy is multiplied by 17 as well as by the square of the coordinate scale.
target = (17 * 19977 * 10000, 17 * 20023 * 10000)


def optimum(counts, L, R):
    terms = [(n, u, v) for n, (u, v) in zip(counts, boxes) if n]
    # At any fixed feasible total, the minimizing entries are a common
    # value clamped to each interval. Sweep this parameter.
    knots = sorted(set(w for n, u, v in terms for w in [u, v]))
    minimum = None
    for a, b in zip(knots, knots[1:]):
        k = S = T = 0
        for n, u, v in terms:
            if u <= a < b <= v:
                k += n
            else:
                x = v if v <= a else u
                S += n * x
                T += n * x * x
        if not k:
            continue
        l = max(a, Q(L - S, k))
        r = min(b, Q(R - S, k))
        if l > r:
            continue
        x = min(r, max(l, Q(S, 17 - k)))
        f = 17 * (T + k * x * x) - (S + k * x) ** 2
        minimum = f if minimum is None else min(minimum, f)
    # A vertex has at most one entry not at an endpoint.
    maximum = None
    for j in range(len(terms)):
        _, l, r = terms[j]
        for choice in product(*(range(n + int(i != j)) for i, (n, u, v) in enumerate(terms))):
            S = T = 0
            for i, ((n, u, v), a) in enumerate(zip(terms, choice)):
                b = n - int(i == j) - a
                S += u * a + v * b
                T += u * u * a + v * v * b
            lo = max(l, L - S)
            hi = min(r, R - S)
            if lo > hi:
                continue
            for x in (lo, hi):
                f = 17 * (T + x * x) - (S + x) ** 2
                maximum = f if maximum is None else max(maximum, f)
    assert minimum is not None and minimum <= maximum
    return minimum, maximum


def walk(k, r, counts, A, B, C, D):
    global tests, live, cases
    if k == len(boxes):
        assert r == 0
        tests += 1
        for l, h in zip(low, high):
            x = max(A, 249920 - 8 * h)
            y = min(B, 250080 - 8 * l)
            if x > y:
                continue
            live += 1
            if 17 * D - max(0, x, -y) ** 2 < target[0] or 17 * C - max(x * x, y * y) > target[1]:
                continue
            a, b = optimum(counts, x, y)
            if b >= target[0] and a <= target[1]:
                left.append((counts, l, h))
            cases += 1
        return
    l, h = boxes[k]
    for n in range(r if k + 1 == len(boxes) else (2 if k == 0 else 0), r + 1):
        walk(
            k + 1,
            r - n,
            counts + [n],
            A + n * l,
            B + n * h,
            C + n * max(0, l, -h) ** 2,
            D + n * max(l * l, h * h),
        )


def run():
    global tests, live, cases, left
    left = []
    tests = live = cases = 0
    walk(0, 16, [], 0, 0, 0, 0)
    assert tests == comb(len(boxes) + 13, 14)
    print("Multisets", tests, "sum intersections", live, "exact extrema", cases)
    print("Rows left", left)
    return left


if __name__ == "__main__":
    assert run() == []
    low = (10000, 10041, 15600) + low[2:]
    high = (10008, 10049) + high[1:]
    boxes = [(20000 - b, 20002 - a) for a, b in zip(low, high)]
    assert run() == [([2, 0, 8, 3, 3, 0, 0, 0, 0, 0], 24992, 25008)]
    print("PASS both interval systems")
