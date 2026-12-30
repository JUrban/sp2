"""Export a rational Gram factorization for the marked tests."""

from fit import loadfile
import sys, numpy as np
import json


def export(src, name):
    M, v = loadfile(src)
    z = v["z"]
    assert M.mode == 0 and M.ramp == 0
    q = 10**14
    scale = lambda a: np.rint(a * q).astype(np.int64).tolist()
    a = scale(z[: M.np] * M.scale)
    gram = []
    for j, k in enumerate(M.mats(z)):
        val, vec = np.linalg.eigh((k + k.T) * 0.5)
        T = vec * np.sqrt(np.maximum(val, 0))
        D = np.full(len(k), np.sqrt(M.sc[j]))
        if j == 0:
            D[0] = np.sqrt(500.0)
        gram.append(scale(D[:, None] * T))
    dat = dict(
        units=q,
        leg=round(1000 * M.hm),
        side=round(1000 * M.wm),
        N=M.N,
        B=a[: M.l],
        eta=a[-1],
        knots=a[M.l : -2],
        marked=a[-2],
        G=gram,
    )
    print(src, "degree", M.d, "upper", M.objective() @ z)
    open(name, "w").write(json.dumps(dat, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    export(*sys.argv[1:])
