"""Package the SOS as lists of signed polynomials, integer bases and positive Gram matrices."""

from exact import linear
from basis import bases
from check import positive
import numpy as np
import sys, lzma, json


def export(raw, final, output):
    A, X, R = linear(6, raw)
    v = np.load(final, allow_pickle=True)["v"]
    pos = 0
    data = []
    lookup = dict(bases(6))
    for ab, K in R:
        n = K.shape[1]
        m = n * (n + 1) // 2
        B = v[pos : pos + m].tolist()
        pos += m
        L = [B[j * (j + 1) // 2 : (j + 1) * (j + 2) // 2] for j in range(n)]
        try:
            positive(L)
        except AssertionError:
            print("problem", ab, n)
            raise
        data.append([lookup[ab], K.tolist(), B])
    assert pos == len(v)
    print("ok", len(data), pos, flush=True)
    with lzma.open(output, "wt") as f:
        json.dump(data, f, separators=(",", ":"))


if __name__ == "__main__":
    export(*sys.argv[1:])
