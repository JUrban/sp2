"""Transform numerical signed interpolation weights to integer moments.

Only used to prepare examples. Neither this conversion nor knowledge of
the interpolation nodes is needed to verify the resulting functionals.
"""

import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

from law import actions, orbits


def transform(x, v, d, B=2000):
    # store per-labelled weights with a common denominator
    g = orbits(d)
    terms = [O[0] for O in g]
    a = {}
    for O, z, w in zip(g, x, v, strict=True):
        u = tuple(round(y * B) for y in z)
        assert max(abs(p / q - y) for p, q, y in zip(u, [B] * 6, z)) < 1.0e-12
        h = round(float(w) * 10**36) * (24 // len(O))
        # Signed weights were spread over each orbit in the solver.
        Z = {tuple(u[p] for p in perm) for _, perm in actions(4)}
        assert len(Z) == len(O)
        for t in Z:
            assert t not in a
            a[t] = h
    a = {(): a}
    # Transform one coordinate at a time, keeping only prefixes that occur.
    for j in range(6):
        f = defaultdict(set)
        for s in terms:
            f[s[:j]].add(s[j])
        b = {}
        for prefix, steps in f.items():
            grouped = defaultdict(list)
            for s, z in a[prefix].items():
                grouped[s[1:]].append((s[0], z))
            for k in steps:
                b[prefix + (k,)] = {t: sum((p**k) * w for p, w in h) for t, h in grouped.items()}
        a = b
    return [a[t][()] * B ** (d - sum(t)) for t in terms]


def main(name, path):
    z = np.load(name)
    N, d, d1 = (int(z[k]) for k in ("N", "d", "d1"))
    y = transform(z["t"], z["x"][:-1], d)
    Path(path).write_text(
        json.dumps({"N": N, "d": d, "d1": d1, "moments": y}, separators=(",", ":")) + "\n"
    )
    print(Path(name).stem, len(y), y[0], flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
