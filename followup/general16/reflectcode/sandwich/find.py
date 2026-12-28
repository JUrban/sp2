"""Generate five parity checks for each extended code in Pottonen's file."""

import bz2
import sys


def span(B):
    X = [0]
    for v in B:
        X.extend([x ^ v for x in X])
    return X


def null(C):
    B = [1 << i for i in range(16)]
    for v in C:
        for i, b in enumerate(B):
            if (v & b).bit_count() % 2:
                B.pop(i)
                B = [x ^ b if (x & v).bit_count() % 2 else x for x in B]
                break
    return B


def kernel(C):
    S = {0}
    for v in sorted(C):
        if v not in S and all(v ^ x in C for x in C):
            S.update([x ^ v for x in S])
    return S


def extend(W, V):
    if len(W) == 32:
        return []
    for i, x in enumerate(V):
        if all((x ^ y).bit_count() == 8 for y in W):
            T = extend(W + [x ^ y for y in W], V[i + 1 :])
            if T is not None:
                return [x] + T
    return None


def test(C):
    H = null(C)
    W = span(H)
    assert 65535 in W and all(x == 65535 or x == 0 or x.bit_count() == 8 for x in W)
    K = kernel(C)
    V = sorted(x for x in span(null(K)) if x.bit_count() == 8 and x not in W)
    T = extend(W, V)
    return 16 - len(H), len(K).bit_length() - 1, None if T is None else H + T


if __name__ == "__main__":
    with bz2.open(sys.argv[1]) as f:
        for n, line in enumerate(f, 1):
            C = {int(x, 16) for x in line.split()}
            assert 0 in C
            d, k, result = test(C)
            assert result is not None
            print(" ".join(f"{x:04x}" for x in result))
    assert n == 2165
