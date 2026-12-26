"""Verify three explicit Leech antipodes, including infinite character rigidity."""
from itertools import combinations
from pathlib import Path
import json

import numpy as np
from flint import fmpz_mat, fmpq_mat
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form

from tworows import two_edge_tree
from leech import eliminate_pair_rows, modular_matrix, pair_tree, shell


def check_stress(R, proj, cols, weighted):
    n = len(cols)
    vals = R[:, cols]
    a, b = np.triu_indices(n)
    A = np.column_stack((vals, vals[:, a]*vals[:, b]))
    assert modular_matrix(np.random.default_rng(42).permutation(A)[:1000]).rank() == n + len(a)
    if weighted:
        # Prescribe a positive multiple of the identity on the section.
        target = np.r_[np.zeros(n, dtype=np.int64), proj[cols[a], cols[b]]]
        assert int(abs(A).max())**2 * len(R) < 2**63
        M = fmpz_mat((A.T @ A).tolist())
        solution = M.solve(fmpz_mat(target[:, None].tolist()))
        weights = fmpq_mat(fmpz_mat(A.tolist())) * solution
        assert min(weights.entries()) > 0
    else:
        E = R.T @ R
        assert not R.sum(0).any()
        assert np.array_equal(E*proj.trace(), E.trace()*proj)


def frequencies(W, fibers, Q, cols, det):
    n = len(cols)
    periods = np.random.default_rng(42).permutation(Q)
    generators, counts = [], []

    def equations(S, p):
        assert p @ p == 32 and not (W @ p).any()
        pair = S[S @ p == -16*det]
        X = 2*pair + det*p
        assert not (X @ p).any() and not (X @ W.T).any()
        return eliminate_pair_rows(X[:, cols], det*p[cols])

    for p in periods:
        candidates = periods[periods @ p == -16]
        if len(fibers) == 1:
            depth = pair_tree(p, candidates, lambda t: equations(fibers[0], t))
        else:
            depth = two_edge_tree(p, candidates, lambda t: tuple(equations(S, t) for S in fibers), n)
        if depth is None:
            continue
        generators.append(p)
        counts.append(depth)
        if len(generators) >= n:
            H = hermite_normal_form(Matrix(np.vstack((W, generators)).T))
            if H.shape == (24, 24) and abs(H.det()) == det*2**36:
                print(f"{n}D generated period lattice from {len(generators)} periods, "
                      f"branch depths {counts}")
                return
    raise AssertionError("Insufficient generators")


def verify(P, W):
    k = len(W)
    n = 24-k
    assert W.shape == (k, 24) and np.max(np.abs(W)) <= 4
    assert all(np.any(np.all(P == w, axis=1)) for w in W)
    assert not ((W @ W.T) % 8).any()
    G = Matrix(W @ W.T // 8)
    det = int(G.det())
    J = np.array(G.adjugate()).astype(np.int64)
    assert det == {19: 300, 20: 125, 21: 36}[n] and np.max(np.abs(J)) <= 160
    proj = 8*det*np.eye(24, dtype=np.int64) - W.T @ J @ W
    cols = np.array(Matrix(proj).rref()[1])
    assert len(cols) == n
    raw_profiles = P @ W.T
    assert not (raw_profiles % 8).any()
    profiles = raw_profiles // 8
    periods = P[np.all(profiles == 0, axis=1)]
    marks = np.vstack((np.zeros((1, k), dtype=np.int64), np.eye(k, dtype=np.int64)))
    assert all(np.any(np.all(profiles == q, axis=1)) for q in marks)
    beta = max((x-y) @ J @ (x-y) for x, y in combinations(marks, 2))
    assert beta == {19: 160, 20: 50, 21: 15}[n]
    edges = {}
    for i, j in combinations(range(k+1), 2):
        q = marks[i] - marks[j]
        if q @ J @ q != beta:
            continue
        R = det * P[np.all(profiles == q, axis=1)] - (q @ J @ W)[None, :]
        assert len(R) == {19: 2011, 20: 4750, 21: 9072}[n]
        assert np.max(np.abs(R)) <= 1500 and np.all(R @ W.T == 0)
        check_stress(R, proj, cols, n == 19)
        edges[i, j] = R
    if n == 19:
        assert set(edges) == {(0, 4), (0, 5), (4, 5), (1, 2), (1, 3), (2, 3)}
        anchors = [[(0, 4), (0, 5)], [(1, 2), (1, 3)]]
    else:
        assert (n == 20 and len(edges) == 10) or (n == 21 and set(edges) == {
            (0, 1), (0, 2), (1, 3), (2, 3)})
        anchors = [[(0, 1)]]
    print(f"{n}D det {det}, beta {beta}/{det}, "
          f"{len(edges)} positively stressed edges of rank {n*(n+3)//2}")
    for keys in anchors:
        frequencies(W, [edges[key] for key in keys], periods, cols, det)


if __name__ == "__main__":
    data = json.loads(Path(__file__).with_name("normals.json").read_text())
    points = shell().astype(np.int64)
    for dimension in (19, 20, 21):
        verify(points, np.array(data[str(dimension)], dtype=np.int64))

