"""Direct finite checks for the two types. All coordinate arrays are doubled."""

import numpy as np
from itertools import combinations
from collections import Counter
import check


def configuration(h, roots, inside, outside):
    u, v = roots[roots @ h == 10]
    assert np.array_equal(u + v, h)
    assert u @ v == 2
    P = inside[inside @ h == 12]
    assert len(P) == 30
    Q = outside[outside @ h == 10]
    assert len(Q) == 8190
    W = outside[outside @ h == 8]
    assert np.count_nonzero(W @ P.T == 12, axis=1).max() == 1
    x = (Q @ P.T == 12).sum(axis=1)
    y = ((h - Q) @ P.T == 12).sum(axis=1)
    assert set(x + y) == {2, 4}
    special = x + y == 4
    assert np.array_equal(special, np.isin(Q @ u, [2, 8]))
    print("h", h.tolist(), "missing", len(P), "common", len(Q))
    tab = Counter(map(tuple, np.c_[x, y, Q @ u].tolist()))
    print("multiplicities and four times product with first root", sorted(tab.items()))
    # Standardize coordinates on the hyperplane perpendicular to u using a frame.
    E = np.vstack([u, P[P @ u == 8] - u])
    F = np.vstack([v, P[P @ v == 8] - v])
    assert np.array_equal(E @ E.T, 8 * np.eye(16, dtype=int))
    assert np.array_equal(F @ F.T, 8 * np.eye(16, dtype=int))
    assert np.all(abs(E @ F.T) == 2)
    chars = (E @ F.T < 0).astype(np.int16)
    cols = []
    for i in range(16):
        if len(np.unique(chars[:, cols + [i]], axis=0)) > 1 << len(cols):
            cols.append(i)
    assert len(cols) == 4
    index = chars[:, cols] @ np.array([1, 2, 4, 8])
    assert index[0] == 0 and set(index) == set(range(16))
    R = roots[(roots @ u == 0) & (roots @ v == 0)]
    assert len(R) == 630
    special_points = np.vstack([u + R, v + R])
    assert len(special_points) == len(set(map(tuple, special_points))) == special.sum()
    assert set(map(tuple, special_points)) == set(map(tuple, Q[special]))
    # Normalize R. Check the exact signed four-set model for both input types.
    dots = R @ E[index.argsort()].T
    assert set(dots.ravel().tolist()) == {-4, 0, 4}
    z = (dots // 4).astype(np.int16)
    assert np.array_equal((R @ R.T), 2 * (z @ z.T))
    assert set(map(tuple, z.tolist())) == canonical
    print(len(R), "normalized vectors, Gram and list match")


def signed():
    for a, b, c, d in combinations(range(1, 16), 4):
        if a ^ b ^ c ^ d:
            continue
        for i, j in combinations([a, b, c, d], 2):
            yield tuple((1 if k in [i, j] else -1) if k in [a, b, c, d] else 0 for k in range(16))


if __name__ == "__main__":
    canonical = set(signed())
    assert len(canonical) == 630
    roots = np.array([v for _, v in check.points(2)], np.int16)
    data = np.array([(int(check.label(a, u) == (0, 0)), *u) for a, u in check.points(4)], np.int16)
    assert len(roots) == 4320 and data.shape == (522720, 17)
    assert data[:, 0].sum() == 4320
    for h in [[3] + [1] * 7 + [2] + [0] * 7, [-1] + [1] * 7 + [2] * 3 + [0] * 5]:
        configuration(
            np.array(h, np.int16), roots, data[data[:, 0] == 1, 1:], data[data[:, 0] == 0, 1:]
        )
    print("PASS")
