"""Recompute all four tables by backward recurrence and compare every integer."""

from pathlib import Path
import numpy as np
from flint import fmpz_mat, fmpq_poly
from fractions import Fraction as Q
import hashlib, json, lzma, sys
from math import comb, lcm, prod


def ensure(condition):
    if not condition:
        raise ValueError("invalid input")


def checked_matrices(data):
    ensure(len(data["Y"]) == 37)
    out = []
    for k, Y in enumerate(data["Y"]):
        z = 39 - k
        ensure([len(row) for row in Y] == list(range(z, 0, -1)))
        ensure(all(type(t) is int for row in Y for t in row))
        C = np.array([[Y[min(i, j)][abs(i - j)] for j in range(z)] for i in range(z)], dtype=object)
        # Sylvester's criterion, leading principal minors.
        for i in range(1, z + 1):
            ensure(fmpz_mat(C[:i, :i].tolist()).det() > 0)
        out.append(C)
    return out


def features(C, b, r):
    n = len(C)
    # Row j gives the polynomial replacing the j-th feature. The upper side freezes
    # the ordinary powers at 1/2. Every row is scaled by r.
    a = np.zeros((n, n), dtype=object)
    if not b:
        for i in range(n - 2):
            a[i, i] = r
    else:
        for i in range(n - 2):
            a[i, 0] = r // (2**i)
        for i in (1, 2):
            for j in range(i + 1):
                coef = r * alpha**i * comb(i, j) * Q(-1, 2) ** (i - j)
                ensure(coef.denominator == 1)
                a[n - 3 + i, j] = int(coef)
    return a


def backward(Y, u, v, r, D):
    # W(t;u,v) by backward recurrence. D divisible by all recurrence denominators
    # along any path. All divisions below are exact by the product construction.
    A = np.zeros((1, 1, 1), dtype=object)
    B = A.copy()
    for k in range(36, -1, -1):
        m = 39 - k
        a = np.zeros((m, m, m), dtype=object)
        w = features(Y[k], u, r)
        z = features(Y[k], v, r)
        a[0, :, :] = D * ((w.T @ Y[k]) @ z)
        if k < 36:
            ensure(not np.any(A % (13 + k)))
            g = (A // (13 + k)) * (13 + 2 * k)
            a[1:, :-1, :-1] += g
            a[:-1, 1:, 1:] -= g
        if k < 35:
            # The second successor is still unscaled in B.
            ensure(not np.any(B % (14 + k)))
            b = B // (14 + k) * (k + 1)
            a[:-2, :-2, :-2] -= b
            a[:-2, 2:, 2:] -= b
            a[:-2, 2:, :-2] += b
            a[:-2, :-2, 2:] += b
        # Keep the original A for the next second successor.
        B, A = A, a
    return A


def single(W, side, b, m):
    X = fmpq_poly([0, 1])
    a, z = fmpq_poly([1]), X
    total = fmpq_poly([sum(b) + m * 2**202])
    for j, u in enumerate(b, 1):
        total += m * u * z
        a, z = z, ((2 * j + 14) * X * z - j * a) / (j + 14)
    # Diagonal from W(1;t,t) rather than from the individual blocks.
    at = W.sum(0)
    diag = [0] * (2 * len(at) - 1)
    for i, j in np.ndindex(at.shape):
        diag[i + j] += at[i, j]
    D = fmpq_poly(diag) / denW
    if side:
        D *= 1 - (2 * X - 1) * alpha.numerator / (2 * alpha.denominator)
    return total + D


def bernstein(d, l, r):
    # Express t^k as (l(1-s)+rs)^k and elevate by (1-s+s)^(d-k).
    den = lcm(*(comb(d, i) for i in range(d + 1)))
    v = lcm(l.denominator, r.denominator)
    L, R = int(l * v), int(r * v)
    result = []
    for k in range(d + 1):
        f = [comb(k, j) * L ** (k - j) * R**j * v ** (d - k) for j in range(k + 1)]
        g = [comb(d - k, j) for j in range(d - k + 1)]
        T = np.convolve(np.asarray(f, dtype=object), np.asarray(g, dtype=object))
        result.append([int(e) * (den // comb(d, i)) for i, e in enumerate(T)])
    return fmpz_mat(result).transpose(), den * v**d


def elevation(W, d, iv):
    ans = np.zeros((d + 1,) * 3, dtype=object)
    m = min(len(W), d + 1)
    select = W[:m, :m, :m]
    ensure(np.count_nonzero(W) == np.count_nonzero(select))
    ans[:m, :m, :m] = select
    h = d + 1
    den = 1
    for lr in iv:
        B, D = bernstein(d, *lr)
        den *= D
        mm = B * fmpz_mat(ans.reshape(h, h * h).tolist())
        ans = np.array(mm.tolist(), dtype=object).reshape(h, h, h).transpose(1, 2, 0)
    return [int(x) for x in ans.ravel()], den


def compare(Z, E, d, iv, data, table, zone):
    m = data["N"] - 1
    unit = cap.denominator
    unit <<= 29 - (unit - 1).bit_length()
    C = [zone, unit, int(cap * unit), d]
    v, den = elevation(Z, d, iv)
    den *= 3 * m * denW * 2**190
    C.extend((x * (m - 1) + den - 1) // den for x in v)
    for lr, edge in zip(iv, E):
        B, v = bernstein(2 * d, *lr)
        ensure(edge.degree() <= 2 * d)
        poly = fmpz_mat([[int(edge.numer()[i])] for i in range(2 * d + 1)])
        den = 3 * m * int(edge.denom()) * v * 2**190
        C.extend((int(t[0]) + den - 1) // den for t in (B * poly).tolist())
    C.extend([m - 1, len(data["tilt"])])
    for row in data["tilt"]:
        C.extend(row)
    if len(sys.argv) > 3:
        ensure(len(sys.argv) == 4 and sys.argv[3] == "--write")
        with open(table, "w") as out:
            print(*C[:4], file=out)
            print(*C[4:], file=out)
        print("sector", zone, "wrote", len(C), "integers", flush=True)
        return
    expected = list(map(int, Path(table).read_text().split()))
    if C != expected:
        for i, (x, y) in enumerate(zip(C, expected)):
            if x != y:
                raise ValueError((zone, i, x, y))
        raise ValueError("length differs")
    print("sector", zone, "all", len(C), "integers match", flush=True)


if __name__ == "__main__":
    raw = lzma.decompress(Path(sys.argv[1]).read_bytes())
    print("uncompressed sha256", hashlib.sha256(raw).hexdigest(), flush=True)
    data = json.loads(raw)
    ensure(data["bits"] == 232 and data["price_bits"] == 42 and 4 <= data["N"] <= 10000)
    Y = checked_matrices(data)
    b = data["b"]
    ensure(len(b) == 72 and all(type(x) is int and x >= 0 for x in b))
    h = Q(*data["h"])
    ensure(0 < h <= Q(4, 15))
    cap = 1 - 2 / (4 + h)
    alpha = 8 / h
    r = 2**36 * alpha.denominator**2
    D = prod(range(13, 49))
    denW = D * r * r
    print("N", data["N"], "h", h, "all leading principal minors positive", flush=True)
    W = {(u, v): backward(Y, u, v, r, D) for u, v in np.ndindex((2, 2))}
    edge = [single(W[i, i], i, b, data["N"] - 1) for i in range(2)]
    parts = [(Q(-1), Q(1, 2)), (Q(1, 2), cap)]
    for zone in range(4):
        sides = [0] * (3 - zone) + [1] * zone
        i, j, k = sides
        Z = W[j, k] + W[k, i].transpose(2, 0, 1) + W[i, j].transpose(1, 2, 0)
        compare(
            Z,
            [edge[a] for a in sides],
            39 if zone else 36,
            [parts[a] for a in sides],
            data,
            sys.argv[2] + str(zone),
            zone,
        )
