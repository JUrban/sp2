"""A small edit of an optimal packing preserving an overloaded vacancy."""

import io
import runpy
from collections import Counter
from contextlib import redirect_stdout

import numpy as np

from suite import ROOT, F, decompose, index, report


def group():
    z = np.arange(1024)
    words = ((z[:, None] >> np.arange(8)) & 1) * 2 + ((z[:, None] >> 8) & 1)
    words[:, 0] += 4 * (z >> 9)
    assert np.array_equal(index(words), z)
    add = index(words[:, None, :] + words[None, :, :])
    # Genuine set of places in an H by H torus, with periods twice D8.
    a, b = np.indices((1024, 1024))
    a, b = a.ravel(), b.ravel()
    mask = a % 256 + 256 * (b % 256)
    syn = np.zeros_like(mask)
    for i in range(16):
        syn ^= (16 + i) * ((mask >> i) & 1)
    opt = (((a ^ b) & 256) > 0) & (syn == 8)
    assert opt.sum() == 16384
    # Short displacements with all lifts.
    Z = decompose()
    steps = []
    for k in range(4):
        t = []
        for i in range(k + 1):
            t.append(
                (1024 * index(np.array(Z[i]))[:, None] + index(np.array(Z[k - i]))[None, :]).ravel()
            )
        steps.append(np.concatenate(t))
    return opt, steps, add


def main():
    opt, steps, add = group()

    def move(i, d):
        return 1024 * add[i // 1024, d // 1024] + add[i % 1024, d % 1024]

    def shell(x, k):
        return move(x, steps[k])

    with redirect_stdout(io.StringIO()):
        P = np.array(runpy.run_path(ROOT / "integer/sections/twolayer/spill.py")["P"])
    locations = 1024 * index(P[:, :8]) + index(P[:, 8:])
    assert opt[locations[2:]].all() and not opt[locations[:2]].any()
    # Check that every vacancy has score 512 at the start by using
    # all 64 cosets of the binary construction. This is a translate of
    # the subgroup defined by equal layers and vanishing syndrome.
    L = np.full(2**20, -1, dtype=np.int32)
    tab = np.flatnonzero(opt)
    # Translate to the subgroup. Its index is 64.
    tab = move(tab[0], tab)
    assert 0 in tab
    j = 0
    for i in range(2**20):
        if L[i] >= 0:
            continue
        t = move(i, tab)
        assert np.all(L[t] < 0)
        value = sum(w * int(opt[shell(t[0], k)].sum()) for k, w in enumerate((0, 116, 16, 1)))
        assert value == 512 * (1 - int(opt[t[0]]))
        L[t] = value
        j += 1
    assert j == 64 and np.array_equal(L, 512 * (~opt))
    changes = Counter({int(x): 1 for x in locations[:2]})
    for x in locations[:2]:
        print("Insert", x, "old neighbors", [(k, int(opt[shell(x, k)].sum())) for k in range(1, 4)])
        for k in range(1, 4):
            for d in shell(x, k):
                if opt[d]:
                    changes[int(d)] = -1
    Y = opt.copy()
    for x, v in changes.items():
        Y[x] = not opt[x]
        for k, w in enumerate((0, 116, 16, 1)):
            np.add.at(L, shell(x, k), v * w)
    assert Y[locations].all()
    assert L.min() >= 0 and not L[Y].any()
    assert L.sum() == 32256 * Y.sum()
    print("Score at the origin", L[0], "deleted", len(changes) - 2, "left", Y.sum())
    hist = np.bincount(L[~Y])
    report("Filled vacancy", F(int(Y.sum()), 16384), range(len(hist)), 512, hist)
    print(
        "At threshold",
        hist[512],
        "above",
        hist[513:].sum(),
        "total excess",
        sum(i * n for i, n in enumerate(hist[512:])),
    )
    print("Scores above 512", [(i + 512, int(k)) for i, k in enumerate(hist[512:]) if k])


if __name__ == "__main__":
    main()
