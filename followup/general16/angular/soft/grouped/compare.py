"""Independent expansion in normalized cosines. Uses the vendored zonal and polar routines."""

from fractions import Fraction as Q
import json
import lzma
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "record"))
from kr.upper_bounds.kernel import gegen, bern_map, trans
from kr.upper_bounds.neighbors import adaptive

D = 2**28
d = 36
h = d + 1
den = 2**72 * D ** (d + 1)
off = 2**42


def row(Y, k, a, b):
    # For normalized cosine u, multiply a monomial of degree i by (ab/D)^i.
    A = []
    for i, base in enumerate(Y["F"][k]):
        p = D ** (d - k - i) * (a * b) ** i
        r = [v * D * p for v in base]
        if k < 10:
            for j in range(4):
                r[j] += p * ((D - a * a) * Y["T"][k][i][j] + (D - b * b) * Y["V"][k][i][j])
        A.append(r)
    return A


def block(Y, k, a, b, c):
    # x=ab, y=bc, common vertex b. The lengths supply (ac/D)^k.
    L = row(Y, k, b, a)
    R = row(Y, k, b, c)
    m = (D * a * c) ** k
    return [[m * sum(x * y for x, y in zip(u, v)) for v in R] for u in L]


def rooted(Y, a, b, c):
    # H_{k+1}=[(2k+13)(z-xy)H_k-k(1-x^2)(1-y^2)H_{k-1}]/(13+k).
    # Clenshaw from k=d to zero in normalized coordinates. Clear
    # (13+k)...(12+d) at step k. No symmetry of the two legs is assumed.
    newer = older = []
    out = 1
    t = h * h + h
    for k in reversed(range(h)):
        if k < d:
            out *= k + 13
        R = [0] * (h**3)
        for i, col in enumerate(block(Y, k, a, b, c)):
            for j, v in enumerate(col):
                R[(i * h + j) * h] = v * out
        for j, y in enumerate(newer):
            if y:
                w = (13 + 2 * k) * y
                R[j + 1] += w
                R[j + t] -= w
        for j, y in enumerate(older):
            if y:
                w = (k + 1) * (13 + k) * y
                R[j] -= w
                R[j + 2 * h] += w
                R[j + 2 * h * h] += w
                R[j + 2 * t] -= w
        newer, older = R, newer
    return newer, out * den**2


def diagonal(Y, a, b):
    # Insert 1-u^2 by Horner, with a the root.
    R = []
    for k in reversed(range(h)):
        A = R + [0, 0]
        for j, y in enumerate(R):
            A[j + 2] -= y
        for i, col in enumerate(block(Y, k, b, a, b)):
            for j, w in enumerate(col):
                A[i + j] += w
        R = A
    return [Q(v, den**2) for v in R[: 2 * d + 1]]


def edge(Y, M, a, b, w, v):
    m = Y["N"] - 1
    S = [Q(0)] * (2 * d + 1)
    for u, k in zip(gegen(16, 2 * d)[1:], Y["b"]):
        q = Q(k, 2**144) / sum(u)
        for i, p in enumerate(u):
            S[i] += q * p
    S[0] += sum(S) * (w / (m + 1 - w) + v / (m + 1 - v)) / 2
    P, R = diagonal(Y, a, b), diagonal(Y, b, a)
    L, B = bern_map(2 * d)
    f = Q(m - 1, 3 * m)
    poly = [
        f * ((v * x + w * y) / (2 * (M - w - v)) + m * z / (m + 1 - w - v)) * Q(D, a * b) ** i
        for i, (x, y, z) in enumerate(zip(P, R, S))
    ]
    poly[0] += Q(1, 3 * 2**30)
    return [-((-off * sum(x * y for x, y in zip(p, poly))) // L) for p in B]


def allowance(e, i):
    b = Q(i + 1, 64)
    x = Q(e - 1, e)
    h = x * x / (2 + 2 * b)
    a = Q(1, 2 * e**2) / (1 - b)
    y = Q(1, 2) - h + a
    if y < 0:
        return min(15, (1 - (1 - h) / y) // 1)
    u = y / (Q(16335**2, D) - h - a)
    assert 0 <= u <= Q(3, 10)
    p = (1 + u) / (1 + 14 * u)

    # Ordinary powers, followed by triangular elimination.
    def test(t, k):
        v = [-u * t * t, t * t - 2 * u * t, 2 * t - u, 1]
        if k == 4:
            v = [a + b for a, b in zip([0] + v, v + [0])]
        top = sum(v)
        C = gegen(14, k)
        for j in range(k, 0, -1):
            if v[j] < 0:
                return 10000
            factor = v[j] / C[j][-1]
            for m, s in enumerate(C[j]):
                v[m] -= factor * s
        return top // v[0] if v[0] > 0 else 10000

    best = test(p, 3)
    if 8 * u > 1:
        best = min(best, test(1 / (16 * u), 4))
    return best


def reconstruct(Y, labels):
    z = [Y["z"][i] for i in labels]
    wt = [Y["w"][i] for i in labels]
    w = [Q(x, 1000) for x in wt]
    N = 7220
    M = 7244 if min(z) == 16335 else N
    assert Y["N"] == N
    (a, b, c) = z
    U, s = rooted(Y, a, b, c)
    V, _ = rooted(Y, b, c, a)
    W, _ = rooted(Y, c, a, b)
    T = [
        U[(i * h + j) * h + k] + V[(j * h + k) * h + i] + W[(k * h + i) * h + j]
        for i in range(h)
        for j in range(h)
        for k in range(h)
    ]
    L, B = bern_map(d)
    f = s * 3 * (N - 1)
    for i in range(3):
        q = z[i] * z[(i + 1) % 3]
        A = [[u * D**k * q ** (d - k) for k, u in enumerate(col)] for col in B]
        T = trans(T, h, A)
        f *= q**d * L
    out = z + wt + [d] + [-((-x * off * (N - 2)) // f) for x in T]
    for i in range(3):
        j = (i + 1) % 3
        out += edge(Y, M, z[i], z[j], w[i], w[j])
    p = Y["prices"]
    out += [N - 2, 16] + p[:227] + [allowance(e, i) for e in [16, 64, 256] for i in range(-30, 23)]
    out += p[227:299] + list(adaptive(16)) + p[299:] + [0, len(Y["tilt"])]
    return out + [x for r in Y["tilt"] for x in r] + [0]


if __name__ == "__main__":
    assert __debug__
    Y = json.loads(lzma.decompress(Path(sys.argv[1]).read_bytes()))
    data = reconstruct(Y, list(map(int, sys.argv[2])))
    other = list(map(int, Path(sys.argv[3]).read_text().split()))
    if data != other:
        j = next(i for i, row in enumerate(zip(data, other)) if row[0] != row[1])
        raise ValueError((j, data[j], other[j]))
    print(sys.argv[2], len(data), "integers match the Clenshaw reconstruction")
