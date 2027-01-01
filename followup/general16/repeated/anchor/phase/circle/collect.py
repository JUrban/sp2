"""Produce a candidate exact certificate. Run verify.py to check it."""

from solve import solve
from multiprocessing import Pool
from pathlib import Path
import numpy as np
import json

spans = [
    (0, 230, 8),
    (230, 275, 10),
    (275, 325, 12),
    (325, 350, 16),
    (350, 375, 16),
    (375, 390, 20),
    *((i, i + 10, 20) for i in range(390, 460, 10)),
    (460, 475, 20),
    (475, 487, 20),
    (487, 500, 20),
    (500, 512, 20),
    (512, 525, 20),
    (525, 537, 16),
    (537, 550, 16),
    (550, 575, 16),
    (575, 600, 16),
    (600, 630, 16),
    (630, 660, 16),
    (660, 690, 16),
    (690, 720, 16),
]


def produce(triple):
    a, b, n = triple
    x, m = solve(a, b, n)
    scale = 10**10
    k = np.rint(x * (scale + 100000)).astype(np.int64)
    t = k[: 6 * (n + 1)].reshape(6, -1)
    p = k[6 * (n + 1) :].reshape(11, -1)
    for i in (1, 2, 5):
        t[i, 0] = t[i, -1] = 0
    t[0] = np.maximum(t[0] + 300, np.abs(t[1]) + np.abs(t[2]))
    t[4] = np.maximum(t[4], np.abs(t[5]))
    t[3] = np.maximum(t[3], 0)
    p[[0, 4], :] -= 10000
    print(a, b, n, round(m, 9), flush=True)
    return [a, b, n, t.tolist(), p.tolist()]


if __name__ == "__main__":
    with Pool(10) as pool:
        out = pool.map(produce, spans, chunksize=1)
    Path("weights.json").write_text(
        "\n".join(json.dumps(y, separators=(",", ":")) for y in out) + "\n"
    )
