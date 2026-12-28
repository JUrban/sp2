"""Exact Bernstein tests for the five-translate criterion.
Run from this directory. The radial lower bound is checked by core.py.
"""

from core import (
    Data,
    X,
    Y,
    Z,
    Q,
    basis,
    taper,
    constant,
    bilinear,
    zonal,
    poly,
    upper_series,
    comb,
    lcm,
    fac,
)
from functools import lru_cache
import sys, time
from itertools import combinations_with_replacement
import numpy as np
from flint import fmpz_mat as Mat


class Forms(Data):
    def __init__(self, file):
        super().__init__(file)
        self.rad_deg = 17

    def angle(self, i, long):
        p = self.p
        s, t = basis(X, self.k), basis(Y, self.k)
        u = (X + Y - 2) * (1 - Z) / 2 if long else (X + Y - Z) / 2
        P = constant(0)
        for j, M in enumerate(self.block(i)):
            w = zonal(2 * j)
            P += bilinear(M, s, t) * sum(
                w.at(2 * l) * u ** (2 * l) * (X * Y) ** (p - l) for l in range(j + 1)
            )
        if not long:
            P *= taper(X) * taper(Y) * Z**p
        return P.reduce()

    @lru_cache(None)
    def approx(self, i, t):
        # For 2+t/8 <= b <= 2+(t+5)/8
        assert 0 <= t <= 35
        m = 2 + Q(2 * t + 5, 16)
        h = Q(5, 16)
        a, b = upper_series(8 * m, 186)
        c, e = upper_series(8 * h, 47)
        P = self.H[i](m + h * X)
        norm = sum(abs(x) for x in P.coeffs())
        err = norm * ((1 / a - 1 / b) * e + (e - c) / a)
        W = (P * poly([(-8 * h) ** j / fac(j) for j in range(47)])).coeffs()
        v = [int(x / a) for x in W]
        drop = self.rad_deg + 1
        err = err + len(v) + sum(map(abs, v[drop:]))
        v = v[:drop]
        v[0] += int(err) + 1
        return v, err

    @lru_cache(None)
    def radial(self, i, t):
        v, _ = self.approx(i, t)
        base = (16 * (2 * (X + Y) - Z) - 32 - 2 * t - 5) / 5
        return (poly(v)(base) * (X * Y * Z) ** self.p).reduce()

    @lru_cache(None)
    def tri(self, i):
        a = self.angle(i, False)
        if i != 1:
            return (a + a.permute(1, 2, 0) + a.permute(2, 0, 1)).reduce()
        b = self.angle(3, False)
        return (a + b.permute(1, 2, 0) + b.permute(2, 1, 0)).reduce()

    def cyclic(self, i, j):
        # i=0 is 000, i=1 is AA0, i=2 is AAA
        H = self.tri(i)
        for a, b, c in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]:
            # lower b is 2 + (2*(j[a]+j[b])-j[c]+7)/8
            lo = 2 * (j[a] + j[b]) - j[c] + 7
            if i == 2 and c != 2:
                assert 2 + Q(lo, 8) > self.B
            tag = int(i == 2 or i == 1 and c != 2)
            d = 3 if i == 2 else 2 if (i == 1 and c == 2) else 1
            R = self.radial(tag, lo).permute(*[(a, b, c).index(l) for l in range(3)])
            H += R / d
        return H.reduce()


@lru_cache(None)
def transform(d, l, h):
    m = lcm(l.denominator, h.denominator)
    u, v = int(l * m), int(h * m)
    a = lcm(*(comb(d, i) for i in range(d + 1)))
    M = Mat(
        [
            [
                (a // comb(d, i))
                * m ** (d - j)
                * sum(
                    comb(j, k) * comb(d - j, i - k) * u ** (j - k) * v**k
                    for k in range(min(i, j) + 1)
                )
                for j in range(d + 1)
            ]
            for i in range(d + 1)
        ]
    )
    return M, a * m**d


UNIT = 1 << 41


def bern(f, box, scale, shape=None):
    if shape is None:
        shape = tuple(max(k[i] for k in f.a) + 1 for i in range(3))
    n, m, d = shape
    data = [0] * (n * m * d)
    for (i, j, k), v in f.a.items():
        data[(i * m + j) * d + k] = v
    den = f.b * scale
    for pos, (l, h) in enumerate(box):
        width = shape[pos]
        t, c = transform(width - 1, l, h)
        den *= c
        # columns cycle through the axes
        A = Mat(width, len(data) // width, data)
        data = (t * A).transpose().entries()
    result = [-((-int(x) * UNIT) // den) for x in data]
    assert min(result) > -(1 << 61) and max(result) < (1 << 61)
    return np.array(result, dtype=np.int64).reshape(shape)


def split(a, k):
    src = np.moveaxis(a, k, 0)
    out = np.empty_like(src)
    back = np.empty_like(src)
    t = src
    for j in range(len(t)):
        out[j] = t[0]
        back[-j - 1] = t[-1]
        if len(t) > 1:
            t = (t[:-1] + t[1:] + 1) >> 1
    return np.moveaxis(out, 0, k), np.moveaxis(back, 0, k)


def arms(A, F):
    # Positive common angular denominator (X Y Z)^p
    b = 2 * (X + Y) - Z
    z = 2 * (X + Y - 2)
    d = b - F.L
    e = F.B - b
    DEN = F.eta * (X * Y * Z) ** F.p
    t = Q(1, 80)
    yield 1, F.L, [A]
    yield F.B, 8, [A]
    yield F.L, F.L + t, [A + 160 * d * DEN, A - 80 * (d - 3 * z / 2) * DEN]
    yield F.L + t, F.B - t, [A + 2 * DEN, d * A - (d - 3 * z / 2) * DEN]
    yield F.B - t, F.B, [A + 160 * e * DEN, d * A - 80 * e * (d - 3 * z / 2) * DEN]


def brange(box):
    (l, h), (r, s), (u, v) = box
    return 2 * (l + r) - v, 2 * (h + s) - u


def affine(arr, box, lo, hi):
    # A proposed nonnegative combination is checked coefficient by coefficient.
    if len(arr) != 2 or arr[0].shape != arr[1].shape:
        return False
    A, B = arr
    low, high = brange(box)
    base = [2 * box[0][0], 2 * box[1][0], -box[2][0]]
    delta = [c * (h - l) for c, (l, h) in zip((2, 2, -1), box)]

    def grad(a):
        u = a[:: len(a) - 1, :: a.shape[1] - 1, :: a.shape[2] - 1].astype(float)
        return np.array([np.diff(u, axis=i).mean() for i in range(3)])

    g = grad(B)
    h = grad(A) - g
    d = np.array(delta, float)
    # First try cancelling all derivatives along a band edge.
    ratio = np.dot(h, d) / np.dot(d, d)
    tang = h - ratio * d
    t = np.clip(-np.dot(g, tang) / max(1.0e-25, np.dot(tang, tang)), 0.0, 1.0)
    rate = -np.dot(g + t * h, d) / np.dot(d, d)
    m = max(int(A.max()), int(B.max()), -int(A.min()), -int(B.min()), 1)
    T = min(1 << 20, (1 << 59) // m)
    if T < 1:
        return False

    def prove(theta, rate):
        v = int(round(theta * T))
        assert 0 <= v <= T
        k = int(round(rate * T))
        x = sum(base) - (lo if k >= 0 else hi)
        offset = k * x
        rows = []
        for i, u in enumerate(delta):
            vals = [
                -((-(Q(k * j, A.shape[i] - 1) * u + (offset if i == 0 else 0))) // 1)
                for j in range(A.shape[i])
            ]
            if max(map(abs, vals)) >= (1 << 59):
                return False
            shape = [1, 1, 1]
            shape[i] = len(vals)
            rows.append(np.array(vals, dtype=np.int64).reshape(shape))
        return int((v * A + (T - v) * B + rows[0] + rows[1] + rows[2]).max()) <= 0

    if low <= lo or high >= hi:
        if prove(t, rate):
            return True
    u = np.clip(-np.dot(g, h) / max(1.0e-25, np.dot(h, h)), 0.0, 1.0)
    return prove(u, 0.0)


def region(arr, box, lo, hi, depth=0):
    b0, b1 = brange(box)
    if b1 < lo or b0 > hi:
        return 1
    if any(int(a.max()) <= 0 for a in arr):
        return 1
    if depth >= 6 and affine(arr, box, lo, hi):
        return 1
    if depth > 93:
        raise RuntimeError(
            "region", [(float(l), float(h)) for l, h in box], lo, hi, [int(a.max()) for a in arr]
        )
    k = depth % 3
    l, h = box[k]
    m = (l + h) / 2
    total = 0
    for v, U in zip(zip(*(split(a, k) for a in arr)), [(l, m), (m, h)]):
        total += region(v, box[:k] + (U,) + box[k + 1 :], lo, hi, depth + 1)
    return total


def certify(a, box, depth=0):
    if int(a.max()) <= 0:
        return 1
    if depth > 93:
        raise RuntimeError(
            "unresolved", [(float(l), float(h)) for l, h in box], int(a.max()), int(a.min())
        )
    k = depth % 3
    l, h = box[k]
    m = (l + h) / 2
    total = 0
    for v, U in zip(split(a, k), [(l, m), (m, h)]):
        total += certify(v, box[:k] + (U,) + box[k + 1 :], depth + 1)
    return total


def run(filename, i, start=0, stride=1):
    F = Forms(filename)
    t = time.time()
    print("Begin", i, start, stride, flush=True)
    total = 0
    if i < 4:
        A = F.angle(i, True)
        print("Residual", i, len(A.a), flush=True)
        for u in range(4):
            for v in range(4):
                if i < 3 and v < u:
                    continue
                box = tuple((1 + Q(j, 4), 1 + Q(j + 1, 4)) for j in (u, v)) + ((0, 1),)
                a = bern(A, box, F.scale)
                num = certify(a, box)
                total += num
                print(u, v, a.shape, num, round(time.time() - t, 2), flush=True)
    else:
        j = (0, 2, 1)[i - 4]
        cases = (
            list(combinations_with_replacement(range(8), 3))
            if j != 1
            else [
                (l, r, u) for l, r in combinations_with_replacement(range(8), 2) for u in range(8)
            ]
        )
        for n in range(start, len(cases), stride):
            idx = cases[n]
            box = tuple((1 + Q(y, 8), 1 + Q(y + 1, 8)) for y in idx)
            A = F.cyclic(j, idx)
            a = bern(A, box, F.scale)
            b0, b1 = brange(box)
            if j == 2 and b0 < F.B and b1 > F.L:
                num = 0
                for lo, hi, fs in arms(A, F):
                    if b0 > hi or b1 < lo:
                        continue
                    shape = tuple(max(k[i] for w in fs for k in w.a) + 1 for i in range(3))
                    forms = [a if w is A else bern(w, box, F.scale, shape) for w in fs]
                    m = region(forms, box, lo, hi)
                    num += m
                    print("band", idx, lo, hi, m, round(time.time() - t, 2), flush=True)
            else:
                num = certify(a, box)
            total += num
            if (n - start) % (stride * 5) == 0 or num > 300:
                print(n, idx, a.shape, num, total, round(time.time() - t, 2), flush=True)
    print("Passed", i, start, stride, total, round(time.time() - t, 2))


if __name__ == "__main__":
    filename = sys.argv[1] if len(sys.argv) > 1 else "five.json"
    if len(sys.argv) > 2:
        i = int(sys.argv[2])
        assert 0 <= i <= 6 and len(sys.argv) in (3, 5)
        if len(sys.argv) == 5:
            assert 0 <= int(sys.argv[3]) < int(sys.argv[4]) and i >= 4
        run(filename, *map(int, sys.argv[2:]))
    else:
        Data(filename).check()
        for i in range(7):
            run(filename, i)
        print("All five-translate arithmetic tests passed.")
