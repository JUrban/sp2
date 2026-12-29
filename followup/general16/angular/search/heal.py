from solve import *
from pathlib import Path
import glob


def read_debug(fit, path):
    x = np.loadtxt(path, ndmin=2) / 2**33
    if len(x) == 0:
        return x
    u = np.unique(x.round(3), axis=0, return_index=True)[1]
    y = fit.refine(x[u], 100, 0.00014)
    v = fit.linear(y[:, :3])
    j = sel(y[:, :3], v, 30, 4)
    print("debug", len(x), len(u), "range", v.min(), v.max(), flush=True)
    print(np.round(np.c_[y[j[:12], :3], v[j[:12]]], 7), flush=True)
    return y[sel(y[:, :3], v, 1000, 5), :3]


def heal(fit, a, tag, extra=(), n=7, step=0.035, margin=-3.3, lim=355, k=11):
    history = np.vstack([a["x"], a["z"][:, :3], *extra])
    x = history[sel(history, fit.linear(history), 1800, 5)]
    return iterate(fit, x, tag, n, step, k, margin, lim, None, 178)


if __name__ == "__main__":
    fit, x, a = read(sys.argv[1])
    z = read_debug(fit, sys.argv[2])
    np.save(sys.argv[2] + ".npy", z)
    extra = [z]
    for f in sys.argv[4:]:
        d = np.load(f)
        if type(d) == np.ndarray:
            extra.append(d)
        else:
            extra.append(d["x"][sel(d["x"], d["v"], 200)])
    if os.getenv("EARLY"):
        heal(fit, a, sys.argv[3], extra)
    else:
        heal(fit, a, sys.argv[3], extra, n=10, step=0.065, margin=-0.72)
