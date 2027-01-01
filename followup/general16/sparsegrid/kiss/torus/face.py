"""Average permuted copies of Barnes-Wall for numerical facial reduction."""

from cells import np, sys, membership
from fractions import Fraction as Q
import math
from functools import reduce
from operator import xor
from functools import lru_cache


@lru_cache(None)
def hamming():
    C = [
        i
        for i in range(65536)
        if not i.bit_count() % 2
        and reduce(xor, (j for j in range(16) if i >> j & 1), 0) == 0
    ]
    assert len(C) == 2048
    p = [Q(sum(i.bit_count() == k for i in C), math.comb(16, k)) for k in range(17)]
    scale = math.lcm(*(x.denominator for x in p))
    P = [int(x * scale) for x in p]
    return C, p, scale, P


@lru_cache(None)
def lifted(idx):
    C, p, scale, P = hamming()
    return Q(sum(P[(idx ^ a).bit_count()] for a in C), len(C) * scale)


def average(V):
    T = np.loadtxt("charts", dtype=np.int16).reshape(135, 16, 16)
    C, p, scale, P = hamming()
    ans = []
    for v, z in zip(V, membership(V)):
        U = (v @ T) // 4
        a = Q(0)
        for t in U:
            if all((t - t[0]) % 2 == 0):
                k = sum(1 << j for j, x in enumerate(t) if x & 2)
                if t[0] % 2:
                    a += lifted(k)
                else:
                    a += p[k.bit_count()]
        ans.append((a / 135 + int(z)) / 2)
    return ans


def data(V):
    av = average(V)
    scale = math.lcm(256, *(a.denominator for a in av))
    w = np.array([int(a * scale) - scale // 256 for a in av], np.int64)
    return w, scale


def basis(B, w, verbose=False):
    import flint

    R1 = B.astype(object) @ w.astype(object)
    n = len(B)
    A = flint.fmpz_mat(R1.tolist())
    X, d = A.nullspace()
    g = np.array([[int(X[i, j]) for i in range(n)] for j in range(d)], object)
    z = [(v // math.gcd(*v)).tolist() for v in g]
    E = flint.fmpz_mat(z).lll()
    W = np.array(E.tolist(), np.int64).T
    if verbose:
        a = np.linalg.eigvalsh(np.array(R1, dtype=float))
        print(
            "basis", n, d, W.min(), W.max(), a[0] / a[-1], a[d] / a[-1] if d < n else 0
        )
    assert np.all(R1 @ W == 0)
    return W


def run(path):
    f = np.load(path)
    w, scale = data(f["V"])
    print("scale", scale, "distinct", len(set(w)))
    print("zeros", [str(t) for t, z in zip(f["names"], w) if z == -scale // 256])
    D = {}
    for k in f.files:
        if k not in ("names", "V"):
            B = f[k]
            D[k] = basis(B, w, True)
    np.savez("face" + path, w=w, scale=scale, **D)


if __name__ == "__main__":
    run(sys.argv[1])
