"""Transfer a numerical array to integer weights. Recheck with integral.py."""

import numpy as np
from pathlib import Path
import sys, json


def export(path, out, den=10**6):
    from blocks import Array

    d = np.load(path)
    t = np.rint(d["t"] * den).astype(np.int64)
    r = Array(d["t"])
    assert np.array_equal(d["rep"], r.rep)
    p = np.rint(d["q"] * 1.0e18 / r.cnt4).astype(np.int64)
    data = dict(
        N=int(d["N"]),
        den=den,
        products=t.tolist(),
        entries=[x + [y] for x, y in zip(r.rep.tolist(), p.tolist()) if y > 0],
    )
    Path(out).write_text(json.dumps(data, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    export(*sys.argv[1:])
