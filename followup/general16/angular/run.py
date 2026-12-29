from shell import *

a = np.load(os.environ["G"] + "/flat/fit.npz")


def make():
    spec = ",".join(
        ":".join(str(a[f"cap{i}_{k}"]) for k in ("j", "m", "ell", "f"))
        for i in range(int(a["count"]))
    )
    m = WithCap(float(a["T"]), len(a["z"]) - 1, len(a["aux"]), int(a["p"]), int(a["h"]), spec)
    return m


def probe():
    m = make()
    y = a["Y"]
    V, D, R = m.dom(y)
    sc = np.maximum(1, np.max(abs(R), axis=1)) ** -0.5
    masses = a["dY"] * sc * N
    for p in np.flatnonzero(masses > 0.5)[:18]:
        print(y[p] * m.T, masses[p])
    print(masses[y < 0.002].sum(), masses[y < 0.01].sum(), N)


def task(u, width, b, slope=1):
    m = make()
    m.u = u
    m.width = width
    m.b = b
    m.slope = slope
    y = np.unique(np.r_[a["Y"], np.linspace(0, min(0.01, width) / m.T, 50)])
    st = time.time()
    v = m.solve(([a["x0"], a["x1"]], y, a["X"]))
    print(u, width, b, slope, v, m.ampl.value, "time", time.time() - st, flush=True)


if __name__ == "__main__":
    if len(sys.argv) == 1:
        probe()
    else:
        task(*map(float, sys.argv[1:]))
