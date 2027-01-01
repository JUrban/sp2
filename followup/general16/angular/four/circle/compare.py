"""Numerical comparison to the independently organized circle evaluation."""

import sys
import numpy as np
from pathlib import Path
import batch
import propagate as pr
from ldeg import import_file, spectrum


def compare(json, prob, path, d):
    data = pr.read(json)
    t = data[2]
    bs, C, H = pr.head(data, top=d)
    r, N, q = import_file(prob)
    U = list(batch.matrices(Path(path), bs, C, t, 2))
    E = {(p, b): (J, A) for p, b, J, A in U}
    m = 0.0
    for p, b, M in spectrum(r, N, q, d):
        J, A = E.pop((p, b))
        I = []
        S = []
        w = pr.rt.diagonal(p, b)
        for i, G in enumerate(J):
            for z in G:
                k = (p - b - z) // 2
                I.append(i * (len(w) - b % 2) + k)
                S.append(float(H[i] * w[k]) ** 0.5)
        R = np.array(A, dtype=float) / (4.0 * 2.0**120) / np.outer(S, S)
        v = np.max(abs(R - M[np.ix_(I, I)]))
        if v > 1.0e-6:
            print("failure", p, b, "norm", v)
            a1, a2 = np.unravel_index(np.argmax(abs(R - M[np.ix_(I, I)])), R.shape)
            print(a1, a2, R[a1, a2], M[I[a1], I[a2]])
        m = max(m, v)
    assert all(p + b > d for p, b in E)
    print("largest difference", m, flush=True)
    assert m < 1.0e-6


if __name__ == "__main__":
    compare(*sys.argv[1:4], int(sys.argv[4]))
