"""Round the dual blocks to integral vectors in the original site basis."""

import numpy as np
from assign import solve
from quot import kinds
import json
import sys
import zlib, base64


def save(index, V, B, Q, harmonic, N, rep, blocks, C):
    i, j = rep.T
    Z = np.zeros((5, len(N)))
    for k, (f, ts, L) in enumerate(blocks):
        for d in range(5):
            H = C[1 + 5 * k + d].dual_value
            Z[d] += H.ravel() @ L.reshape(len(ts) ** 2, -1) / np.sqrt(N)
    rows = []
    for z in Z:
        U = z[B]
        assert np.max(abs(U - U.T)) < 1e-6
        s, q = np.linalg.eigh((U + U.T) / 2)
        assert s[0] > -1e-5
        R = (q * np.sqrt(np.maximum(0, s) * (1.0002 if index == 7 else 1.004))) @ q.T
        r = np.rint(R[i, j] * 1000000).astype(np.int64)
        rows.append(r.tolist())
    X = np.array(rows)[:, B] * 1e-6
    D = np.einsum("ijk,il->jkl", X @ X.transpose(0, 2, 1), harmonic)
    diag = D[np.arange(len(V)), np.arange(len(V)), 0].max()
    worst = max(D[:, :, j][(Q + j >= 4) & ((Q != 0) | (j != 0))].max() for j in range(5))
    print("check", index, "diag", diag + 1, "off", worst + 1, "raw", C[0].dual_value, flush=True)
    assert diag + 1 < (49 if index < 11 else 33) and worst + 1 <= 0
    q = kinds()[2][index]
    r = dict(
        functionals=q.tolist(),
        labels=V.tolist(),
        rows=rows,
        orbits=base64.b64encode(zlib.compress(B.astype("<u2").tobytes(), 9)).decode("ascii"),
    )
    with open(f"matrices/{index:02}.json", "w") as out:
        json.dump(r, out, separators=(",", ":"))
        print(file=out)


if __name__ == "__main__":
    for i in map(int, sys.argv[1:]):
        solve(i, 4, save)
