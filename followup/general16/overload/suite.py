"""Four exact tests on periodic completions. All coordinates are integers
in the indicated units. No floating point decisions are made.
"""

import io
import runpy
from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if not __debug__:
    raise SystemExit("Assertions required.")


def report(tag, ratio, counts, target, weights=None):
    if weights is None:
        weights = [1] * len(counts)
    s = Counter()
    for c, w in zip(counts, weights, strict=True):
        if w:
            s[c] += int(w)
    n = sum(s.values())
    A = sum(x * f for x, f in s.items())
    print(tag, "relative density", ratio, "population", n, "score types", len(s))
    print(
        "minimum",
        min(s),
        "maximum",
        max(s),
        "above",
        target,
        sum(f for x, f in s.items() if x > target),
    )
    print("mean", F(A, n), "top scores", [(str(v), s[v]) for v in sorted(s, reverse=True)[:3]])
    assert max(s) > target and A < n * target
    return s


def star():
    model = runpy.run_path(ROOT / "angular/soft/annulus.py")
    y = np.array([[0] * 16] + list(model["vectors"]()) + list(model["outer"]()), np.int32)
    assert len(y) == 8417
    # In sixths, period lattice 21 D16. For a period with squared
    # coefficient length four, use the four-coordinate and axis bounds.
    # For larger periods the triangle inequality suffices.
    A = np.sort(np.abs(y))[:, ::-1]
    assert A[:, 0].max() == 12 and A[:, :2].sum(1).max() == 12 and A[:, :4].sum(1).max() == 24
    D = np.einsum("ij,ij->i", y, y)
    assert D.max() == 192
    hist = np.zeros((len(y), 216), np.int64)

    def add(i, j, cost, base):
        S = D[i, None] + D[None, j] - 2 * (y[i] @ y[j].T)
        if base:
            S[np.arange(len(i)), i] = 216
        else:
            S += cost
        assert S.min(initial=216) >= 144
        u, v = np.where(S < 216)
        np.add.at(hist, (i[u], S[u, v]), 1)

    for k in range(0, len(y), 96):
        add(np.arange(k, min(len(y), k + 96)), np.arange(len(y)), 0, True)
    base = int(hist.sum())
    # If |x-y-21d|^2<216, with d a root, its product with d
    # implies (x-y).d > 42-sqrt(432), hence >=22.
    for a, b in combinations(range(16), 2):
        for c, d in product((-1, 1), repeat=2):
            z = c * y[:, a] + d * y[:, b]
            i = np.flatnonzero(z >= 10)
            j = np.flatnonzero(z <= -10)
            add(i, j, 882 - 42 * (z[i, None] - z[None, j]), False)
    print("Star directed near pairs", base, "extra across periods", int(hist.sum()) - base)
    J = np.flatnonzero(hist.sum(0))
    print("Star squared distances", [(str(F(int(k), 36)), int(hist[:, k].sum())) for k in J])

    def weight(k):
        x = F(int(k), 36)
        return 128 * (6 - x) * (8 - x) / x**5

    W = [weight(k) for k in J]
    counts = [sum(int(x) * u for x, u in zip(row, W)) for row in hist[:, J]]
    assert counts[0] == 4536
    report("Star", 16 * len(y) / (2 * F(7, 2) ** 16), counts, 4320)


def edge():
    with redirect_stdout(io.StringIO()):
        p = runpy.run_path(ROOT / "integer/edge/example.py")["check296"]()
    # In doubled coordinates, periods 4 Z^16. At distance four
    # between different classes only the closest lifts can occur.
    Z = 4 * np.r_[np.eye(16, dtype=np.int32), -np.eye(16, dtype=np.int32)]
    deg = []
    scores = []
    for a in p:
        v = Z.tolist()
        for b in p:
            if a == b:
                continue
            r = [(j - i + 2) % 4 - 2 for i, j in zip(a, b)]
            if sum(x * x for x in r) == 16:
                v.extend(product(*[(-2, 2) if x == -2 else (x,) for x in r]))
        h = np.array(v, np.int32)
        assert np.all((h * h).sum(1) == 16)
        deg.append(len(h))
        # A common contact w of the anchor and v has v.w=8.
        for j in range(0, len(h), 96):
            counts = ((h[j : j + 96] @ h.T) == 8).sum(1)
            scores.extend(counts.tolist())
    print("Edge contact degrees", sorted(Counter(deg).items()))
    s = report("Edge", F(len(p), 4096), scores, 280)
    assert s[296] > 0


def row():
    with redirect_stdout(io.StringIO()):
        p, q = runpy.run_path(ROOT / "integer/sections/odd/check144.py")["extend"](3)
    assert q == (4, 12) + (4,) * 6 + (8,) * 8
    Z = Counter(x[8:] for x in p)

    def score(y):
        return 16 * Z[y] + sum(
            m for z, m in Z.items() if sum((a - b) ** 2 for a, b in zip(z, y)) == 4
        )

    # Vertical vectors have length at most one. Nonzero vertical
    # periods have length at least four, and so give no extra terms.
    assert score((0,) * 8) == 790 and len(Z) == 33
    print("Row scores, unweighted", sorted(Counter(map(score, Z)).items()))
    report("Row", F(16 * len(p), 768 * 4**8), list(map(score, Z)), 768, Z.values())


def index(X):
    # Doubled coordinates in a single copy of H modulo twice D8.
    h = X[..., 0] % 2
    assert np.all(X % 2 == h[..., None])
    v = (X - h[..., None]) // 2
    k = (v // 2).sum(-1) % 2
    return (v % 2) @ (1 << np.arange(8)) + 256 * h + 512 * k


def decompose():
    blocks = [[(0,) * 8]]
    for k in range(1, 4):
        L = []
        for I in combinations(range(8), k):
            for signs in product([-2, 2], repeat=k):
                x = [0] * 8
                for i, s in zip(I, signs):
                    x[i] = s
                L.append(tuple(x))
        if k == 2:
            L.extend(product((-1, 1), repeat=8))
        blocks.append(L)
    return blocks


def vacancy():
    with redirect_stdout(io.StringIO()):
        P = runpy.run_path(ROOT / "integer/sections/twolayer/spill.py")["P"]
    R = decompose()
    Y = np.asarray(P, dtype=np.int32)
    X, Y = Y[:, :8], Y[:, 8:]
    pos = index(X) * 1024 + index(Y)
    assert len(pos) == len(set(pos)) == 483
    # Count with multiplicity, since several short displacements can
    # lead to the same vacancy. A single block contributes its affine
    # half words only at norm two in the range [0,4).
    counts = np.zeros(2**20, dtype=np.int64)
    for k, wt in enumerate((0, 116, 16, 1)):
        if not k:
            continue
        n = 0
        for a in range(k + 1):
            t = index(X[:, None, :] + np.array(R[a], dtype=np.int32))
            u = index(Y[:, None, :] + np.array(R[k - a], dtype=np.int32))
            scores = (1024 * t[:, :, None] + u[:, None, :]).ravel()
            counts += wt * np.bincount(scores, minlength=len(counts))
            n += len(R[a]) * len(R[k - a])
        assert n == [1, 32, 992, 12672][k]
    # The shortest nonzero period has square eight. No other short
    # differences within the code are possible if each score here is zero.
    assert not np.any(counts[pos])
    assert counts[0] >= 513
    assert counts.sum() == 32256 * len(P)
    all_scores = np.bincount(counts)
    all_scores[0] -= len(P)
    assert all_scores.min() >= 0 and all_scores.sum() == 2**20 - len(P)
    report("Vacancy", F(len(P), 16384), range(len(all_scores)), 512, all_scores)


if __name__ == "__main__":
    star()
    edge()
    row()
    vacancy()
