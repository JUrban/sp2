from orbit import *
from pathlib import Path

os.chdir("duplex")


def look(w):
    a = g.lookup(1, w)
    idx = a < 0
    a[idx] = d + g.lookup(2, w[idx])
    assert (a >= 0).all() and (a[idx] >= d).all()
    return a


def pull(u, w):
    return ((u @ v[w, ..., None])[..., 0]) // 4


def part(i):
    f = np.load("stab%d.npz" % i)
    R, C, u = f["R"], f["C"], f["u"]
    A = np.stack([np.load(f"{i}stab{j}.npy") for j in range(len(R))])
    AA = [np.unique(h, return_index=True)[1] for h in A]
    off = np.cumsum([0] + [len(z) for z in AA])
    N = off[-1]
    B = A + off[:-1, None]
    Z = np.concatenate(AA)
    Y = np.repeat(R, np.diff(off))
    I = C[Y]
    J = C[Z]
    MULT = np.concatenate([np.bincount(h) for h in A])
    cnt = np.bincount(C)
    weight = MULT * cnt[I]
    print(i, N, len(R), len(np.unique(Z)), flush=True)

    def p(y, z):
        return B[C[y], look(pull(u[y], z))]

    adj = p(Z, Y)
    print("adjerr", np.bincount(I[adj[adj] != np.arange(N)]))
    assert (adj[adj] == np.arange(N)).all()
    assert (weight[adj] == weight).all()
    return dict(
        x=np.full(N, BAS[i]),
        y=Y,
        z=Z,
        I=I,
        J=J,
        m=MULT,
        off=off,
        cnt=cnt,
        adj=adj,
        weight=weight,
        C=C,
        u=u,
        A=A,
        B=B,
        R=R,
    )


if __name__ == "__main__":
    a, b = part(0), part(1)
    for e in (a, b):
        x, y, z = [e[k] for k in ("x", "y", "z")]
        ids = np.arange(len(x))

        def cls(x, y, z):
            idx = x >= d
            yp = look(pull(T[x], y))
            zp = look(pull(T[x], z))
            r = np.where(idx, b["C"][yp], a["C"][yp])
            h = look(pull(np.where(idx[:, None, None], b["u"][yp], a["u"][yp]), zp))
            w = np.zeros(len(x), np.int32)
            for i, f in enumerate((a, b)):
                k = idx == i
                w[k] = f["B"][r[k], h[k]] + (len(a["x"]) if i else 0)
            return w

        h = len(a["x"]) if e is b else 0
        assert (cls(x, y, z) == h + ids).all()
        e["alt"] = cls(y, x, z)
        e["fx"] = cls(look(-v[x]), y, z) - h
        assert (e["fx"][e["fx"]] == ids).all()
        ii = y >= d
        e["k2"] = np.where(ii, b["C"][look(pull(T[y], z))] + 15, a["C"][look(pull(T[y], z))])
        np.savez("base%d" % (e is b), **e)
    adj = np.r_[a["adj"], b["adj"] + len(a["x"])]
    alt = np.r_[a["alt"], b["alt"]]
    assert (alt[alt] == np.arange(len(alt))).all()
    assert (alt[adj[alt]] == adj[alt[adj]]).all()
    NK = np.r_[a["weight"] * d, b["weight"] * (n - d)]
    assert (NK[alt] == NK).all()
    cnt = np.r_[a["cnt"], b["cnt"]]
    np.savez("common", alt=alt, adj=adj, cnt=cnt)


def init(i):
    data = np.load(f"base{i}.npz")
    return data
