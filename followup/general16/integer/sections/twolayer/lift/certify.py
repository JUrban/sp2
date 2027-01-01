"""Make independently checkable, two-sided certificates from arrays."""

import json
import lzma
import sys
import numpy as np
from pathlib import Path
from check import bases, orbits, replay
from find import evaluate, tables


def rounded(X, s):
    X = (X + X.T) * 0.5
    n = len(X)
    e = np.linalg.eigvalsh(X)[0]
    X += max(0.0, 2.0e-15 - e) * np.eye(n)
    Y = X / np.outer(s, s)
    return [int(round(z * 2.0**112)) for z in Y[np.tril_indices(n)]]


def generate(k, primal, moment, margin=4.0e-8):
    D, out = tables(k)
    assert D == orbits(k)
    assert list(bases(k)) == [(a, b) for a, (b, T) in out.items()]
    with np.load(primal) as f:
        V = {ab: f[str(ab)] for ab in out}
    with np.load(moment) as f:
        y = f["y"]
    tau, S = evaluate(V, y, D, out)
    scale = 2**76
    data = {
        "radius": k,
        "scale": scale,
        "upper": int(np.ceil((tau + margin) * scale)),
        "y": [int(round(max(0, z) * scale)) for z in y[1:]],
        "gram": [rounded(V[ab], np.sqrt(np.diag(T[D[0]]))) for ab, (base, T) in out.items()],
    }
    replay(data)
    return data


def write(data, path):
    with lzma.open(path, "wt", preset=8) as f:
        json.dump(data, f, separators=(",", ":"))


if __name__ == "__main__":
    k = int(sys.argv[1])
    paths = sys.argv[2:]
    write(generate(k, paths[0], paths[-1]), Path(f"r{k:02d}.json.xz"))
