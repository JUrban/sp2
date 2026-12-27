"""Numerical search on the projection radius and taper order."""

from weightcap import *


def env(k, d):
    return type(d)(os.environ[k]) if k in os.environ else d


def run2(m, name, steps):
    start = time.time()
    f = np.load(os.getenv("INIT", "../up1") + ".npz")
    x = []
    for i in range(2):
        a, b = f["x%d" % i], f["dx%d" % i]
        j = np.argsort(-b)
        count = env("KEEP", 270)
        a = np.vstack([a[j[:count]], a[j[count :: env("SUB", 8)]]])
        x.append(chain(a))
    Y = chain(np.r_[cheb(80), f["Y"]])
    _, _, X = m.grid2(4)
    t = f["X"]
    ix = ((t <= 0) | (t >= m.r * m.s)) & (f["dX"] >= env("DUAL", 0.002))
    X = chain(np.r_[X, t[ix]])
    for it in range(steps):
        g = x, Y, X
        val = m.solve(g)
        if val is None:
            return
        print("solve", it, round(time.time() - start, 1), val, list(map(len, x)), flush=True)
        a, b = m.separate2(g)
        print("max", *[float("%.3g" % t.max()) for _, t in a + b], flush=True)
        print("f0", sum(m.z.value), "g0", m.G0.value / (2 * N), flush=True)
        print("worst", *[np.round(v[t.argmax()], 4) for v, t in a], flush=True)
        data = m.data()
        data.update(Y=Y, X=X, val=val, dY=m.duals[0], dX=m.duals[1])
        for i, v in enumerate(x):
            data["x%d" % i] = v
            data["dx%d" % i] = m.duals[i + 2]
        np.savez(name, **data)
        add = [keep(v, t, -1.0e-8) for v, t in a]
        ext = [v[t > -env("XTOL", 2.0e-8)] for v, t in b]
        if not any(map(len, add + ext)):
            return
        cap = env("CULL", 1300)
        if cap and it % 7 == 3:
            x = [v[np.argsort(-w)[:cap]] if len(v) > cap else v for v, w in zip(x, m.duals[2:])]
        x = [chain(np.vstack([v, u])) if len(u) else v for u, v in zip(add, x)]
        Y, X = [chain(np.r_[u, v]) for u, v in zip(ext, [Y, X])]


if __name__ == "__main__":
    T = float(sys.argv[1])
    spec = sys.argv[2]
    name = sys.argv[3]

    def support(x):
        j, m, e, f = x.split(":")
        i = int(j)
        c = float.fromhex(sourcecaps()[i]["s0_hex"])
        l = (T - 1) / (0.5 / (1 - c) - 1)
        return ":".join([j, m, e, str(np.ceil(l * float(f) * 1000) / 1000)])

    spec = ",".join(support(c) for c in spec.split(","))
    print(T, spec, flush=True)
    m = WithCap(T, env("DEG", 73), env("K", 7), env("ANG", 8), env("H", 1), spec)
    m.testfit()
    run2(m, name, env("IT", 22))
