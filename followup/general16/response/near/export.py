from pathlib import Path
import numpy as np, sys, json
from itertools import combinations_with_replacement

for f in sys.argv[1:]:
    a = np.load(f + ".npz")
    scale = 10**14

    def ints(M):
        return [round(float(y) * scale) for y in M]

    blocks = [
        ints([M[i, j] for i, j in combinations_with_replacement(range(len(M)), 2)]) for M in a["A"]
    ]
    doc = dict(
        scale=scale,
        z=ints(a["X"]),
        G=blocks,
        l=ints(a["B"]),
        top=ints([a["top"]])[0],
        eta=ints([a["eta"]])[0],
        M=int(a["bound"]),
        shift=0,
        cut=str(float(a["cut"])),
        den=(1 if f.startswith("near") else 20),
        k=int(a["k"]),
    )
    Path(f + ".json").write_text(json.dumps(doc) + "\n")
