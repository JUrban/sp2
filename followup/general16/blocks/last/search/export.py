from cap import *
from pathlib import Path
import lzma, json, math


def normlist(k):
    return [
        [comb(k - 2 * j, i - j) for i in range(j, k + 1 - j)] + ([1 << k] if j == 0 else [])
        for j in range(k // 2 + 1)
    ] + [[1] for v in range(k)]


def factors(s, fn, scale, cut=1.0e-11):
    r = np.load(fn)
    g = float(r["g"])
    V = r["V"]
    step = float(np.ravel(r["step"])[0])
    D = DR(s, g)
    D.x[:] = r["x"]
    U = D.affine(V, r["step"])
    Z = D.project(2 * U - V)
    Q = Z - (2 * U - V)
    Q[0] *= g / step
    Q[1] /= step
    L = [normlist(k) for k in s.blocks]
    H = [item["mult"] for item in s.items]
    triples = list(product(*[range(len(u)) for u in L]))
    triples.sort(key=lambda t: -np.prod([len(v[i]) for i, v in zip(t, L)]))
    Y = Q[:, s.layout]
    rows = {}
    off = 0
    worst = 0
    kept = 0
    dim = 0
    for t in triples:
        w = kron([np.array(v[i], float) for i, v in zip(t, L)])
        m = math.prod(h[i] for i, h in zip(t, H))
        n = len(w)
        V = Y[:, off : off + n * n].reshape(2, n, n)
        off += n * n
        group = []
        for B in V:
            e, J = np.linalg.eigh((B + B.T) / 2)
            sel = e > cut
            if np.any(sel):
                F = (J[:, sel] / np.sqrt(w[:, None])) * (np.sqrt(e[sel] * np.sqrt(m)))
                F = np.rint(F * scale).astype(np.int64)
                group.append(F.T.tolist())
                kept += F.size
            else:
                group.append([])
            dim += n * n
            worst = min(worst, e.min())
        rows[t] = group
    print("factors", kept, dim, "min", worst, flush=True)
    return [rows[k] for k in sorted(rows)]


def export(fn, dest, scale=10**14, cut=1.0e-11, minodd=63 / 64):
    s = Scheme()
    C, z = raw(s, fn)
    opt = repair(s, C, z, minodd=minodd, verb=True)
    coeff = -opt.ineqlin.marginals
    a = coeff[-1]
    W = np.r_[0, coeff[:-1]]
    E = opt.eqlin.marginals[:-1]
    L = np.zeros(s.n)
    L[s.isok] = E / 4094
    R = make(s.blocks)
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
    H = factors(s, fn, scale, cut)

    def ints(v):
        return [int(round(float(t) * scale**2)) for t in v]

    data = dict(scale=scale, odd=ints([a])[0], phi=ints(L), fourier=ints(Y), tests=H)
    with lzma.open(dest, "wt", preset=3) as stream:
        json.dump(data, stream, separators=(",", ":"))
    print(dest, Path(dest).stat().st_size)


if __name__ == "__main__":
    import math

    export(sys.argv[1], sys.argv[2])
