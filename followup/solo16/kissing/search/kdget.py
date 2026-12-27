from kd import *
from pathlib import Path
import json


def get(f, prec=38):
    d = np.load(f)
    T = Kernel(int(d["r"]), int(d["n"]), bool(d["exact"]))
    assert T.exact
    v = d["z"] * T.norm * (2.0**prec)
    p = 0
    Ms = []
    for m in T.dims:
        V = v[p : p + m * m].reshape(m, m)
        V = np.rint(0.5 * (V + V.T)).astype(np.int64)
        Ms.append(V.tolist())
        p += m * m
    return dict(n=T.n, r=T.r, M=Ms, b=np.rint(v[p:]).astype(np.int64).tolist())


if __name__ == "__main__":
    f = Path(sys.argv[1])
    f.with_suffix(".json").write_text(
        json.dumps(get(f, int(sys.argv[2]) if len(sys.argv) > 2 else 38)) + "\n"
    )
