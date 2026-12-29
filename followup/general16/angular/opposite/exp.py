from extended import *

a = np.load(os.environ["G"] + "/flat/fit.npz")


def make():
    spec = ",".join(
        ":".join(str(a[f"cap{i}_{k}"]) for k in ("j", "m", "ell", "f"))
        for i in range(int(a["count"]))
    )
    m = WithCap(float(a["T"]), len(a["z"]) - 1, len(a["aux"]), int(a["p"]), int(a["h"]), spec)
    return m


m = make()
st = time.time()
v = m.solve(([a["x0"], a["x1"]], a["Y"], a["X"]))
print("result", v, m.gamma.value, "delta", a["val"] - v, time.time() - st)
h = m.quad
print(np.c_[h.r, h.lin, h.V.value].round(5))
np.savez(os.getenv("OUT", "qfit"), **m.data(), qd=h.V.value, rg=h.r, lin=h.lin)
