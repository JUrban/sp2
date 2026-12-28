from s4 import *
from young import combine_y
import lzma, json, math
from pathlib import Path


def grams(s, fn):
    r = np.load(fn)
    g = float(r["g"])
    V = r["V"]
    step = float(np.ravel(r["step"])[0])
    D = Move(s, g)
    D.x[:] = r["x"]
    U = D.affine(V, r["step"])
    Z = D.project(2 * U - V)
    Q = Z - (2 * U - V)
    Q[0] *= g / step
    Q[1] /= step
    k = s.k
    n = s.length
    d = s.item["dims"]
    codes, _, J = combine(n, d, s.alpha)
    t, sizes, B = combine_y(n, d, s.alpha)
    align = inverse(codes, t)
    idx = inverse(s.alpha[s.W].sum(1), t)
    norm = [
        [comb(k - 2 * j, i - j) for i in range(j, k + 1 - j)] + ([1 << k] if j == 0 else [])
        for j in range(k // 2 + 1)
    ] + [[1] for v in range(k)]
    z = np.concatenate([np.sqrt(m / np.outer(v, v).ravel()) for m, v in zip(s.item["mult"], norm)])
    coeff = z[s.W].prod(1) * np.sqrt(orbit_sizes(s.W))
    A = B @ ((J.T @ Q.T)[align] * coeff[idx, None])
    t = 0
    bad = 0
    asym = 0
    H = []
    for d in sizes:
        W = A[t : t + d * d].T.reshape(2, d, d)
        t += d * d
        asym = max(asym, abs(W - W.transpose(0, 2, 1)).max())
        L, P = np.linalg.eigh((W + W.transpose(0, 2, 1)) * 0.5)
        bad = min(bad, L.min())
        H.append((L, P))
    print("Q", len(H), "worst", bad, "asym", asym, flush=True)
    return H


def export(s, fn, dest, scale=10**14, cut=1.0e-12):
    C, z = raw(s, fn)
    opt = repair(s, C, z, verb=True)
    coeff = -opt.ineqlin.marginals
    a = coeff[-1]
    W = np.r_[0, coeff[:-1]]
    E = opt.eqlin.marginals[:-1]
    L = np.zeros(s.n)
    L[s.isok] = E / 4094
    R = syspair(s)
    K = R[2]
    Y = W / R[3]
    print(
        "odd multiplier",
        a,
        "pair",
        max((C + 4094 * L + K @ Y + (R[1] % 2) * a)[s.isok]),
        "dual b",
        -1 - opt.eqlin.marginals[-1],
    )
    idx = s.index[s.active]
    print("triple delta", max((z[s.orbit[idx]] - L[s.T[idx]].mean(1)) * 4094), flush=True)
    H = grams(s, fn)

    def ints(v):
        return [int(round(float(t) * scale**2)) for t in v]

    def pack(L, P):
        a = []
        for e, V in zip(L, P):
            sel = e > cut
            F = np.sqrt(e[sel])[:, None] * V[:, sel].T
            a.append(np.rint(F * scale).astype(np.int64).tolist())
        return a

    data = dict(
        scale=scale, odd=ints([a])[0], phi=ints(L), fourier=ints(Y), tests=[pack(*G) for G in H]
    )
    with lzma.open(dest, "wt", preset=3) as stream:
        json.dump(data, stream, separators=(",", ":"))
    print(dest, Path(dest).stat().st_size)


if __name__ == "__main__":
    s = Power()
    export(s, sys.argv[1], sys.argv[2])
