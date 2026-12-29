from period import *
from scipy.sparse.csgraph import connected_components
import scipy.sparse as sp

bits = cc.bits
ix = cc.index


def parts(gens):
    G = np.stack(gens)
    groups = cc.orbits(G)
    R = []
    offset = 0
    rng = np.random.default_rng(16)
    for i, (q, T) in groups.items():
        dest = ix(bits[q] @ G) if False else np.stack([ix(bits[q] @ h) for h in G])
        inverse = np.zeros(1 << 16, int)
        inverse[q] = np.arange(len(q))
        g, z = np.indices(dest.shape).reshape(2, -1)
        if len(g) > 36:
            sub = rng.choice(len(g), 36, replace=False)
            g, z = g[sub], z[sub]
        target = dest[g, z]
        U = (T[z] @ G[g] @ cc.invert(T[inverse[target]])) % 4
        U = np.unique(U, axis=0)
        x = bits[i] + 2 * bits
        acts = np.stack([ix((x @ h) >> 1) for h in U])
        A = sp.coo_matrix(
            (
                np.ones(acts.size, dtype=np.int8),
                (np.tile(np.arange(len(x)), len(acts)), acts.ravel()),
            ),
            shape=(len(x), len(x)),
        )
        l, c = connected_components(A, directed=False)
        _, f, s = np.unique(c, return_index=True, return_counts=True)
        print(i, len(q), l, flush=True)
        R.append(dict(low=i, q=q, T=T, f=f, s=s * len(q), c=c + offset, x=x[f]))
        offset += l
    return R


def transform(P, D):
    r = []
    for a in P:
        x = (bits[a["low"]] @ a["T"]) % 4
        q = a["q"]
        W = cc.walsh((a["c"][None, :] == a["c"][a["f"], None]).astype(np.int64))
        line = []
        for b in D:
            u = bits[b["low"]]
            phase = cc.real[x @ u % 4]
            t = W[:, ix(a["T"] @ u)] * phase
            y = np.empty_like(t)
            # sum over low indices by character at the representative
            for z in b["f"]:
                val = t @ (1 - 2 * (bits[q] @ bits[z] % 2))
                line.append(val)
        r.append(np.array(line))
    return np.hstack(r)


def make():
    B = cc.grid()
    G, H = cc.automorphisms(B)
    P = parts(G)
    D = parts(H)
    T = transform(P, D)
    print("matrix", T.shape, flush=True)
    s = np.concatenate([a["s"] for a in P])
    r = np.concatenate([a["s"] for a in D])
    assert np.all(T[0] == s)
    M = (T.T * r[None, :]) // s[:, None]
    assert np.all(M @ T == np.eye(len(T), dtype=np.int64) * 2**32)
    print("orthogonal", flush=True)
    x = np.vstack([a["x"] for a in P])
    U = np.vstack([a["x"] for a in D])
    A = cc.integral(2 * B)
    G0 = cc.integral(2 * B.inv())
    V = x @ A
    inn = (V @ G0) // 4 % 4
    Lcrit = (V @ A.T) % 4
    Lmask = np.all(Lcrit == 0, axis=1)
    norm = (V * V).sum(axis=1) // 4
    data = [
        np.r_[0, np.zeros(15, dtype=int)],
        np.load("base.npz")["P"][0],
        np.load("base.npz")["Y"][0],
        Z[0],
        Z[len(Z) - 1],
        X[0],
    ]

    def lookup(w, P, gens):
        z = w @ G0 // 4 % 4
        y = ix(z)
        st = next(a for a in P if y in a["q"])
        h = cc.invert(st["T"][st["q"] == y])[0]
        return st["c"][ix(z @ h // 2)]

    sel = np.array([lookup(w, P, G) for w in data])
    print("shells", sel, s[sel])
    np.savez("fourG", F=T, L=Lmask, V=V, s=s, r=r, M=M, sel=sel, high=U @ G0.T, norm=norm)


if __name__ == "__main__":
    make()


def quick():
    file = "tolo.npz"
    if not os.path.exists(file):
        B = cc.grid()
        g, h = cc.automorphisms(B)
        P = parts(g)
        Q = np.zeros((65536, 16, 16), np.int32)
        Z = np.zeros(65536, np.int32)
        W = np.stack([a["c"] for a in P])
        for j, a in enumerate(P):
            Z[a["q"]] = j
            for k in range(0, len(a["q"]), 3000):
                t = a["q"][k : k + 3000]
                Q[t] = cc.invert(a["T"][k : k + 3000])
        np.savez(file, Q=Q.astype(np.int8), Z=Z, W=W, C=cc.integral(2 * B.inv()))
    g = np.load(file)
    Q, Z, W, C = [g[n] for n in ("Q", "Z", "W", "C")]

    def lookup(w):
        a = w @ C // 4 % 4
        low = cc.index(a)
        return W[Z[low], cc.index(((a[:, None, :] @ Q[low])[:, 0, :] // 2) % 2)]

    return lookup
