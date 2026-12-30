"""Expand the mixed-radius proof with integers. No numerical packages required."""

import argparse
from fractions import Fraction as R
from pathlib import Path

import json
import lzma
from math import lcm, comb
import hashlib
import importlib.util


def local(name, path):
    spec = importlib.util.spec_from_file_location(name, Path(__file__).resolve().parent / path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


shell = local("shell", "../shell/input.py")
caps = local("caps", "../caps.py")
need = shell.require
D = 2**28
B = 2**72
d = 36
h = d + 1
P = [shell.poly(15, k) for k in range(d + 1)]
G = [shell.poly(16, k) for k in range(2 * d + 1)]
scale = lcm(*(x.denominator for p in P + G for x in p))


def check(Y):
    need(Y["n"] == 16 and Y["bits"] == 72 and Y["grid"] == 42)
    need(type(Y["N"]) == int and Y["N"] == 7220)
    need(len(Y["b"]) == 72 and all(type(x) == int and x >= 0 for x in Y["b"]))
    need(len(Y["F"]) == h and len(Y["T"]) == len(Y["V"]) == 10)
    for name in ["F", "T", "V"]:
        for k, M in enumerate(Y[name]):
            need(len(M) == h - k)
            need(
                all(
                    len(r) == (h - k if name == "F" else 4) and all(type(x) == int for x in r)
                    for r in M
                )
            )
    need(Y["z"] == [16370, 16357, 16345, 16335] and Y["w"] == [1000, 985, 971, 958])
    need(all(type(x) == int for x in Y["z"] + Y["w"]))
    need(4 * D * 1000 <= 4025 * min(Y["z"]) ** 2)


def coefficients(Y, root, leg, k):
    M = [[x * D for x in r] for r in Y["F"][k]]
    if k < len(Y["T"]):
        for a, b, c in zip(M, Y["T"][k], Y["V"][k]):
            for i, (p, q) in enumerate(zip(b, c)):
                a[i] += (D - root) * p + (D - leg) * q
    return M


def cross(S, T):
    return [[sum(x * y for x, y in zip(s, t)) for t in T] for s in S]


def grow(X, f, g):
    # Multiply by (f - D^2 x^2)(g - D^2 y^2)
    s = len(X)
    U = [[0] * (s + 2) for _ in range(s + 2)]
    a, b, c, d2 = f * g, -f * D * D, -g * D * D, D**4
    for i, r in enumerate(X):
        for j, t in enumerate(r):
            U[i][j] += a * t
            U[i][j + 2] += b * t
            U[i + 2][j] += c * t
            U[i + 2][j + 2] += d2 * t
    return U


def product(r, M, X, k, f):
    # Add f * (r - D^2 x^2)^k * diag(X) to M
    a = [0] * (2 * len(X) - 1)
    for i, v in enumerate(X):
        for j, y in enumerate(v):
            a[i + j] += y
    for l in range(k + 1):
        m = f * comb(k, l) * r ** (k - l) * (-D * D) ** l
        for i, v in enumerate(a):
            M[i + 2 * l] += v * m


def root(Y, a, b, c):
    # root a, right leg b, left leg c. Independent variables x=ab,y=bc,z=ca.
    T = [0] * (h**3)
    E1 = [0] * (2 * d + 1)
    E2 = E1.copy()
    for k, row in enumerate(P):
        U = coefficients(Y, a, b, k)
        V = coefficients(Y, a, c, k)
        fac = (a * D) ** (d - k)
        product(a * b, E1, cross(U, U), k, fac * scale)
        product(a * c, E2, cross(V, V), k, fac * scale)
        X = cross(U, V)
        for l, value in enumerate(row):
            if l:
                X = grow(X, a * b, a * c)
            p = k - 2 * l
            w = fac * int(value * scale) * D**p
            for y in range(p + 1):
                s = p - y
                v = w * comb(p, y) * a**y * (-D) ** s
                off = (s * h + y) * h + s
                for i, u in enumerate(X):
                    for j, t in enumerate(u):
                        T[off + j] += v * t
                    off += h * h
    return T, E1, E2, (D * a) ** d * scale * (D * B) ** 2


def edge(Y, a, b):
    # P_k(xD/(ab))
    E = [0] * (2 * d + 1)
    for k, t in enumerate(Y["b"], 1):
        for j, m in enumerate(G[k]):
            r = k - 2 * j
            E[r] += t * int(m * scale) * D**r * (a * b) ** (2 * d - r)
    return E, scale * B**2 * (a * b) ** (2 * d)


def construct(Y, labels):
    N = Y["N"]
    M = 7244 if 3 in labels else N
    z = [Y["z"][a] for a in labels]
    w = [R(Y["w"][a], 1000) for a in labels]
    r = [a * a for a in z]
    T = [[0] * h**3 for _ in range(3)]
    p = [0] * 3
    K = [[] for _ in range(3)]
    f = R(N - 2, N - 1)
    for i in range(3):
        j = (i + 1) % 3
        k = (i - 1) % 3
        T[i], e, g, b = root(Y, r[i], r[j], r[k])
        p[i] = R(f, 3 * b)
        K[i].append((e, f * w[j] / (6 * b * (M - w[i] - w[j]))))
        K[k].append((g, f * w[k] / (6 * b * (M - w[i] - w[k]))))
        u, v = edge(Y, z[i], z[j])
        correction = (w[i] / (N - w[i]) + w[j] / (N - w[j])) / 2
        w0 = R(N - 2, 3 * (N - w[i] - w[j]))
        K[i].append((u, w0 / v))
        K[i].append(([sum(Y["b"])], w0 * correction / B**2))
        K[i].append(([1], R(1, 3 * 2**30)))
    den = lcm(*(x.denominator for x in p))
    aa, bb, cc = [int(x * den) for x in p]
    s = [
        aa * T[0][(i * h + j) * h + k]
        + bb * T[1][(j * h + k) * h + i]
        + cc * T[2][(k * h + i) * h + j]
        for i in range(h)
        for j in range(h)
        for k in range(h)
    ]
    C, m = shell.bernstein(d)
    for stride in [1, h, h * h]:
        span = h * stride
        for start in range(0, len(s), span):
            for j in range(start, start + stride):
                a = s[j : j + span : stride]
                s[j : j + span : stride] = [sum(x * y for x, y in zip(row, a)) for row in C]
    table = [[-((-x << 42) // (den * m**3)) for x in s]]
    C, m = shell.bernstein(2 * d)
    for g in K:
        e = [0] * (2 * d + 1)
        den = lcm(*(q.denominator for _, q in g))
        for t, q in g:
            a = int(q * den)
            for i, b in enumerate(t):
                e[i] += a * b
        table.append([-((-(sum(x * y for x, y in zip(r, e))) << 42) // (den * m)) for r in C])
    need(all(abs(x) < 2**114 for row in table for x in row))
    return table


def prices(Y):
    q = R(min(Y["z"]) ** 2, D)
    shell.projected = lambda e, i, m: caps.cap(e, i, q)[0]
    return shell.charges(Y)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fit", type=Path)
    parser.add_argument("labels")
    parser.add_argument("--out", type=Path, required=True)
    opt = parser.parse_args()
    idx = list(map(int, opt.labels))
    need(len(idx) == 3 and max(idx) < 4)
    raw = lzma.decompress(opt.fit.read_bytes())
    Y = json.loads(raw)
    check(Y)
    print("Uncompressed SHA-256", hashlib.sha256(raw).hexdigest())
    print("Expanding", idx, "at N", Y["N"], flush=True)
    result = construct(Y, idx)
    with opt.out.open("w") as stream:
        print(*(Y["z"][i] for i in idx), file=stream)
        print(*(Y["w"][i] for i in idx), file=stream)
        print(d, file=stream)
        for row in result + list(prices(Y)):
            print(*row, file=stream)
        print(0, file=stream)


if __name__ == "__main__":
    main()
