"""Optional solver for the separation-31 certificates."""
from split_check import K
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
import json


def generate(t):
    k = 28 - t
    pairs = [(i, j) for i in range(t+1) for j in range(k+1)
             if (i+j) % 2 == 0 and i+j >= 8]
    pairs.extend((-1, j) for j in range(k+1) if t+4*j+8*(j == 0) >= 31)
    rows, tags = [], []
    for p in range(t+1):
        for q in range(k+1):
            for s in ([1, -1] if p == 0 else [0]):
                row = [(K(t, p, i) if i >= 0 else s)*K(k, q, j)
                       for i, j in [(0, 0)]+pairs]
                rows.append(row)
                tags.append((p, q, s))
    if t == 23:
        rows.append([161.11-1.01*1597.125] + [
            ((1.11 if i >= 0 else -0.1) - (i in (10, 14, 18, 20, 22)))*(j == 0)
            for i, j in pairs])
        tags.append((-1, 0, 0))
    mat = np.array(rows)
    scale = 1/np.sqrt(abs(mat[:, 0]))
    res = linprog(mat[:, 0]*scale, mat[:, 1:].T*scale, -np.ones(len(pairs)),
                  options={"threads": 1})
    assert res.success
    return [[*tag, round(x*10**17)] for tag, x in zip(tags, res.x*scale) if x > 0]


if __name__ == "__main__":
    table = {t: generate(t) for t in (7, 11, 15, 19, 23)}
    Path(__file__).with_name("low.json").write_text(json.dumps(table)+"\n")
