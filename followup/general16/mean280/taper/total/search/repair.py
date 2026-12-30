from solve import *
from pathlib import Path
import itertools


def samples(path, fit):
    p = Path(path)
    lines = open(p).read().splitlines()
    y = np.array(
        [list(map(int, t.split())) for t in lines if t.startswith(" ") and len(t.split()) == 3],
        dtype=float,
    )
    if not len(y):
        return np.empty((0, 3))
    U = int(open(p.with_name("test." + p.name[-1])).readline().split()[1])
    y /= 2 * U
    y.sort(axis=1)
    print("cells", path, len(y), np.min(y, axis=0), np.max(y, axis=0), flush=True)
    _, i = np.unique(y.round(4), axis=0, return_index=True)
    rng = np.random.default_rng(16)
    if len(i) > 3600:
        i = rng.choice(i, 3600, replace=False)
    v = fit.refine(y[i], 84, 0.000059)
    val = fit.linear(v[:, :3])
    print("max", len(i), val.min(), val.max(), np.sum(val > 0), flush=True)
    print(np.round(np.c_[v[:, :3], val][sel(v[:, :3], val, 12, 4)], 8), flush=True)
    return v[sel(v[:, :3], val, 1000, 5), :3]


if __name__ == "__main__":
    fit, x, a = read(sys.argv[1])
    sampleset = []
    for f in sys.argv[2:]:
        if f.endswith(".npy"):
            sampleset.append(np.load(f))
        else:
            sampleset.append(samples(f, fit))
    joined = np.vstack(sampleset)
    if os.getenv("SAVE"):
        np.save(os.getenv("SAVE"), joined)
    if os.getenv("OUT"):
        tag = os.getenv("OUT")
        w = np.vstack([joined, x, a["z"][:, :3]])
        w = w[sel(w, fit.linear(w), 1970, 5)]
        iterate(
            fit,
            w,
            tag,
            int(os.getenv("N", "12")),
            float(os.getenv("STEP", ".065")),
            int(os.getenv("K", "13")),
            float(os.getenv("M", "-1.6")),
            474,
            None,
            161,
        )
