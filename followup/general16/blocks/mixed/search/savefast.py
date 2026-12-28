from faudit import *
from young import combine_y
import lzma, json, math
from pathlib import Path


def transfer(k, n):
    X, item = local(k)
    d = item["dims"]
    alpha = multiplier(len(X))
    norm = [
        [comb(k - 2 * j, i - j) for i in range(j, k + 1 - j)] + ([1 << k] if j == 0 else [])
        for j in range(k // 2 + 1)
    ] + [[1] for v in range(k)]
    z = np.concatenate([np.sqrt(m / np.outer(v, v).ravel()) for m, v in zip(item["mult"], norm)])
    if n == 1:
        return sparse.diags(z).tocsr(), d
    W = multisets(n, len(X))
    codes, _, J = combine(n, d, alpha)
    t, sizes, B = combine_y(n, d, alpha)
    align = inverse(codes, t)
    idx = inverse(alpha[W].sum(1), t)
    coeff = z[W].prod(1) * np.sqrt(orbit_sizes(W))
    return (B @ sparse.diags(coeff[idx]) @ J.T.tocsr()[align]).tocsr(), sizes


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
    maps, dims = zip(*(transfer(*p) for p in s.parts))
    layout, sizes = tensor_layout(dims)
    A = generic(maps)[0](Q)[:, layout]
    t = 0
    bad = 0
    asym = 0
    H = []
    for d in sizes:
        W = A[:, t : t + d * d].reshape(2, d, d)
        t += d * d
        asym = max(asym, abs(W - W.transpose(0, 2, 1)).max())
        L, P = np.linalg.eigh((W + W.transpose(0, 2, 1)) * 0.5)
        bad = min(bad, L.min())
        H.append((L, P))
    print("Q", len(H), "worst", bad, "asym", asym, flush=True)
    return H


def export(s, fn, dest, target, scale=10**14, cut=1.0e-13):
    C, z = raw(s, fn)
    opt = repair(s, C, z, verb=True, minodd=target)
    coeff = -opt.ineqlin.marginals
    a = coeff[-1]
    W = np.r_[0, coeff[:-1]]
    E = opt.eqlin.marginals[:-1]
    L = np.zeros(s.n)
    L[s.isok] = E / 4094
    K, d = symmetric(s)
    Y = W / d
    mod = 2 if list(s.blocks) == [2, 2, 6, 6] else 1
    print(
        "bad multiplier",
        a,
        "pair",
        max((C + 4094 * L + K @ Y + (s.cost % mod != 0) * a)[s.isok]),
        "dual b",
        -1 - opt.eqlin.marginals[-1],
    )
    idx = s.index[s.active]
    print("triple delta", max((z[s.orbit[idx]] - L[s.T[idx]].mean(1)) * 4094), flush=True)
    np.savez(dest + ".coef", h=a, L=L, Y=Y)
    if 1 + C[0] - opt.fun > 4096.0001:
        return
    H = grams(s, fn)

    def ints(v):
        return [int(round(float(t) * scale**2)) for t in v]

    def pack(L, P):
        a = []
        for e, V in zip(L, P):
            sel = e > cut
            F = np.sqrt(e[sel])[:, None] * V[:, sel].T
            assert np.max(np.abs(F * scale), initial=0) < 2**62
            a.append(np.rint(F * scale).astype(np.int64).tolist())
        return a

    data = dict(
        blocks=s.blocks.tolist(),
        coefficient=ints([a])[0],
        phi=ints(L),
        fourier=ints(Y),
        tests=[pack(*G) for G in H],
    )
    with lzma.open(dest, "wb", preset=0) as stream:
        stream.write(json.dumps(data, separators=(",", ":")).encode())
    print(dest, Path(dest).stat().st_size)


if __name__ == "__main__":
    s = Multi([int(k) for k in sys.argv[1]])
    export(s, sys.argv[2] + ".npz", sys.argv[3] + ".json.xz", float(sys.argv[4]))
