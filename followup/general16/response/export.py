"""Write proposed JSON data. Run both exact checks after this step."""

from pathlib import Path
import numpy as np, sys, json
from itertools import combinations_with_replacement
from decimal import Decimal

for f in sys.argv[1:]:
    a = np.load(f + ".npz")
    scale = 10**14

    def ints(M):
        return [round(float(y) * scale) for y in M]

    mode = str(a["mode"])
    if mode == "pairs":
        doc = ints(a["X"])
    else:
        blocks = [
            ints([M[i, j] for i, j in combinations_with_replacement(range(len(M)), 2)])
            for M in a["A"]
        ]
        bound = format(Decimal(str(a["bound"])).normalize(), "f")
        doc = dict(
            scale=scale,
            z=ints(a["X"]),
            G=blocks,
            l=ints(a["B"]),
            top=ints([a["top"]])[0],
            eta=ints([a["eta"]])[0],
            M=bound,
        )
        if mode != "density":
            doc.update(M=str(float(a["bound"])), shift=int(a["direction"]))
        doc["k"] = int(a["k"])
        if mode == "upper":
            doc["z"] = [0] * len(doc["z"])
    Path(f + ".json").write_text(json.dumps(doc) + "\n")
