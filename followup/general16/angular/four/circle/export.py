"""Write the total mass of a projective orbit to an integer table."""

import sys
import json
from pathlib import Path
import numpy as np


def write(source, dest, b):
    f = np.load(source)
    t = np.rint(f["t"] * b).astype(int)
    assert np.max(abs(t / b - f["t"])) < 1e-10
    I = np.where(f["rep"] == 0, len(t) - 1, abs(f["rep"]) - 1)
    Q = t[I] * np.sign(f["rep"])
    data = {"N": int(f["N"]), "den": b, "values": t.tolist(), "entries": []}
    for V, w in zip(Q.tolist(), f["q"]):
        n = round(float(w) * 10**18)
        if n > 0:
            data["entries"].append(V + [n])
    Path(dest).write_text(json.dumps(data, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    write(sys.argv[1], sys.argv[2], int(sys.argv[3]))
