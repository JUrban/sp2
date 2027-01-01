"""Find rational dual coefficients by projecting onto exact linear constraints."""

import math, lzma, json
from cells import np, sys, membership
from scipy.linalg import qr
import flint


def make(path, inp, out, places=25):
    data = np.load(path)
    face = np.load("face" + path)
    Z = np.load(inp)
    V = data["V"]
    d = (V * V).sum(1) // 4
    L = membership(V)
    k = [
        i
        for i in np.flatnonzero(d == 16)
        if np.all(V[i] % 2 == 0) and membership(V[i, None, :] // 2)[0]
    ]
    assert len(k) == 1
    k = int(k[0])
    eq = [3, 4] + [
        i
        for i in range(len(V))
        if i != k and d[i] >= 6 and face["w"][i] != -face["scale"] // 256
    ]
    print(
        "positive pair exceptions",
        [
            (str(data["names"][i]), i)
            for i in range(len(V))
            if d[i] >= 6 and d[i] % 2 == 0 and i not in eq
        ],
    )
    target = np.array([1, 120] + [0] * (len(eq) - 2), object)
    indices = []
    vals = []
    mats = []
    H = {}
    for l in Z:
        H[l] = W = face[l]
        C = Z[l]
        tmp = (
            np.asarray(W.T, dtype=object)
            @ np.asarray(data[l].transpose(2, 0, 1), dtype=object)
            @ W
        )
        for i in range(len(C)):
            for j in range(i + 1):
                indices.append((l, i, j))
                vals.append(C[i, j])
                mats.append(tmp[:, i, j] * (1 if i == j else 2))
    E = np.stack(mats, axis=1)
    A = E[eq]
    B = A.astype(float)
    B /= np.linalg.norm(B, axis=1)[:, None]
    m = np.linalg.matrix_rank(B, 1.0e-10)
    r = qr(B.T, pivoting=True, mode="economic")[2][:m]
    s = qr(B[r], pivoting=True, mode="economic")[2][:m]
    print("constraints", m, len(eq), "condition", np.linalg.cond(B[r][:, s]))
    N = 10**places
    v = np.array([int(round(z * N)) for z in vals], object)
    t = target * N - A @ v
    P = flint.fmpz_mat(A[r][:, s].tolist())
    y = P.solve(flint.fmpz_mat(t[r, None].tolist()))
    den = math.lcm(*(int(x.denominator) for x in y))
    v *= den
    N *= den
    for j, x in zip(s, y):
        v[j] += int(x.numerator) * (den // int(x.denominator))
    assert np.array_equal(A @ v, target * N)
    mats = {l: np.zeros(Z[l].shape, object) for l in Z}
    for (l, i, j), x in zip(indices, v):
        mats[l][i, j] = mats[l][j, i] = x
    q = E @ v
    assert q.sum() == 256 * (N + q[0] + q[k])
    assert q[k] > 0
    assert all(x <= 0 for i, x in enumerate(q) if d[i] >= 6 and i != k)
    print(
        "den digits",
        len(str(N)),
        "origin",
        q[0] / N,
        "period",
        q[k] / N,
        "alpha",
        q[5] / N / 512,
        "negative at seven",
        q[9] / N,
    )
    proof = {"scale": N, "blocks": []}
    for l, C in mats.items():
        w = np.linalg.eigvalsh((C / N).astype(float))
        Q = flint.fmpz_mat(C.tolist())
        assert all(
            (-1) ** (len(C) - j) * int(x) > 0
            for j, x in enumerate(Q.charpoly().coeffs())
        )
        print(l, w[0], w[-1])
        proof["blocks"].append(
            {"anchor": int(l[1:]), "basis": H[l].tolist(), "gram": C.tolist()}
        )
    with lzma.open(out, "wt") as f:
        json.dump(proof, f, separators=(",", ":"))


if __name__ == "__main__":
    make(*sys.argv[1:])
