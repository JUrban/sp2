import sys

sys.path.insert(0, "kr")
from upper_bounds import edge_basis as eb, neighbors, common
import numpy as np
import lzma, json
import hashlib
from pathlib import Path

raw = lzma.decompress(Path("kr/upper_bounds/neighbors_16.json.xz").read_bytes())
if (
    hashlib.sha256(raw).hexdigest()
    != "cf6482937555c27797745abcb29a49505400334684b470839c61530900a7df95"
):
    raise ValueError("Unexpected starting point")
data = json.loads(raw)
N = data["N"]
m = N - 1
n = 16
norm = eb.normalization(N)
try:
    f = np.load("krY.npz")
    b = f["b"]
    F = [f["f" + str(i)] for i in range(len(data["Y"]))]
except FileNotFoundError:
    b, F = eb.start(data, True)
    np.savez("krY", b=b, **{"f" + str(i): u for i, u in enumerate(F)})
prices = np.array(data["prices"]) / 2 ** data["grid"] / norm
