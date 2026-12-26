"""Generate one two-slice Krawtchouk certificate for the 24+4 case."""
from collections import defaultdict
from pathlib import Path
import json
import numpy as np
from scipy.optimize import linprog
from split_check import K


def generate():
    m = 3900
    same = [0]+list(range(8, 25, 2))
    other = list(range(6, 25, 2))
    rows, tags = [], []
    for j in range(1, 13):
        for x, y in ([(1, 0), (0, 1)] +
                     [(1, 2**(p/8)*s) for p in range(-48, 49) for s in (-1, 1)]):
            rows.append([x*x*K(24, j, i) for i in same]+[y*y*K(24, j, i) for i in same]
                        + [2*x*y*K(24, j, i) for i in other])
            tags.append((j, x, y))
    A = np.array(rows)
    scale = 1/np.maximum(np.max(abs(A), axis=1), 1)**.7
    E = np.zeros((4, A.shape[1]))
    E[0, 0] = 1
    E[1, :len(same)] = 1
    E[2, len(same):2*len(same)] = 1
    E[3, 2*len(same):] = 1
    r = linprog(np.eye(A.shape[1])[len(same)], -A*scale[:, None], np.zeros(len(A)),
                E, [1, m, m, m], options={"threads": 1})
    assert r.success
    d = defaultdict(lambda: [0, 0, 0])
    for (j, x, y), z in zip(tags, -r.ineqlin.marginals*scale):
        w = round(z*10**19)
        x, y = round(x*10**11), round(y*10**11)
        d[j][0] += w*x*x
        d[j][1] += w*y*y
        d[j][2] += w*x*y
    print(m/r.fun)
    return [[j, *row] for j, row in d.items() if any(row)]


if __name__ == "__main__":
    Path(__file__).with_name("adjacent.json").write_text(json.dumps(generate())+"\n")
