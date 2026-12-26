"""Integer shell data for projected Leech contact checks."""
from itertools import combinations
from collections import Counter

import numpy as np


def golay():
    code = [0]
    for i in range(12):
        code.extend([x ^ (0xae3 << i) for x in code])
    code = [x | ((x.bit_count() & 1) << 23) for x in code]
    assert len(set(code)) == 4096
    assert Counter(x.bit_count() for x in code) == {0: 1, 8: 759, 12: 2576, 16: 759, 24: 1}
    return code


def shell():
    parts = []
    signs = np.array([[(1 - 2 * ((k >> i) & 1)) * 2 for i in range(8)]
                      for k in range(256) if k.bit_count() % 2 == 0])
    axes = np.array([(i, j) for i, j in combinations(range(24), 2)])
    for a in (-4, 4):
        for b in (-4, 4):
            part = np.zeros((len(axes), 24), dtype=np.int16)
            part[np.arange(len(axes))[:, None], axes] = (a, b)
            parts.append(part)
    code = golay()
    for word in code:
        if word.bit_count() == 8:
            part = np.zeros((128, 24), dtype=np.int16)
            part[:, [i for i in range(24) if (word >> i) & 1]] = signs
            parts.append(part)
    unit = np.array([[1 - 2 * ((word >> i) & 1) for i in range(24)] for word in code], dtype=np.int16)
    for k in range(24):
        part = unit.copy()
        part[:, k] *= -3
        parts.append(part)
    all_points = np.concatenate(parts)
    assert all_points.shape == (196560, 24)
    assert np.all(np.sum(all_points**2, axis=1) == 32)
    return all_points


def projected_fiber(points, pattern):
    m = len(pattern)
    selected = np.ptp(points[:, :m] - np.array(pattern), axis=1) == 0
    p = points[selected].astype(np.int64)
    return np.column_stack((p[:, :m].sum(axis=1), p[:, m:]))


PRIME = 101


def modular_matrix(values):
    from flint import nmod_mat
    return nmod_mat((values % PRIME).tolist(), PRIME)


def pair_constraints(S, p, m):
    """Return equations on the symmetric tensor, after eliminating linear terms."""
    D = np.array([1] + [m]*(S.shape[1]-1))
    pairs = S[S @ (p*D) == -16*m]
    X = 2*pairs + p
    assert np.max(np.abs(p)) <= 12 and np.max(np.abs(X)) <= 36
    assert (p*D) @ p == 32*m and np.all(X @ (p*D) == 0)
    return eliminate_pair_rows(X, p)


def eliminate_pair_rows(X, p):
    n = len(p)
    assert np.max(np.abs(p)) <= 2000 and np.max(np.abs(X)) <= 10000
    if modular_matrix(X).rank() != n-1:
        return None
    a, b = np.triu_indices(n)
    rows = np.column_stack((X, X[:, a]*X[:, b] - p[a]*p[b]))
    M, rank = modular_matrix(rows).rref()
    return np.array(M.tolist()[n-1:rank], dtype=np.int32)[:, n:]


def kernel(rows):
    mat, d = modular_matrix(rows).nullspace()
    return np.array(mat.tolist(), dtype=np.int32)[:, :d]


def mul(A, B):
    # All entries and partial sums fit exactly in signed int32.
    assert A.shape[1] <= 350
    assert np.max(np.abs(A)) <= 100 and np.max(np.abs(B)) <= 100
    return (A @ B) % PRIME


def pair_tree(p, candidates, equations, coordinate_case=False):
    initial = equations(p)
    if initial is None:
        return None
    spaces = [(kernel(initial), p != 0)]
    # If chi(p) != 1 then at least one of q and q+p has phase different from one.
    count = 0
    for q in candidates:
        if coordinate_case and (np.max(np.abs(q)) != 2 or np.max(np.abs(q+p)) != 2):
            continue
        left, right = (equations(u) for u in (q, q+p))
        if left is None or right is None:
            continue
        count += 1
        children = []
        for B, mask in spaces:
            for A, t in ((left, q), (right, q+p)):
                N = kernel(mul(A, B))
                new_mask = mask & (t != 0)
                if N.shape[1]:
                    if coordinate_case and N.shape[1] == np.count_nonzero(new_mask) == 1:
                        # This coordinate square survives all real constraints.
                        continue
                    children.append((mul(B, N), new_mask))
        spaces = children
        if not spaces:
            break
        assert count < 30 and len(spaces) <= 1024
    assert not spaces
    return count


def verify_frequencies(S, periods, m, d_cert):
    import sympy as sp
    from sympy.matrices.normalforms import hermite_normal_form
    n = len(S[0])
    D = np.array([1] + [m]*(n-1))
    rng = np.random.default_rng(42)
    periods = rng.permutation(periods)
    generators = []
    depth = []
    for p in periods:
        if n == 20 and np.max(np.abs(p)) != 2:
            continue
        count = pair_tree(p, periods[periods @ (p*D) == -16*m],
                          lambda u: pair_constraints(S, u, m), n == 20)
        if count is None:
            continue
        generators.append(p)
        depth.append(count)
        if len(generators) >= n:
            H = hermite_normal_form(sp.Matrix(np.array(generators).T))
            if H.shape == (n, n) and abs(H.det()) == d_cert:
                print(f"{n}D generated lattice of determinant {d_cert} with {len(generators)} periods")
                print(f"Pair eliminations per period: {depth}")
                return
    raise AssertionError("Insufficient generators")


def check_moment(S, m, count, full_rank=False):
    n = S.shape[1]
    assert len(S) == count and np.all(S.sum(axis=0) == 0)
    second = S.T @ S
    assert second[1, 1] > 0
    assert np.array_equal(second, second[1, 1]*np.diag([m] + [1]*(n-1)))
    if full_rank:
        # A subset already gives the full linear and quadratic rank.
        A = np.random.default_rng(42).permutation(S)[:1000]
        a, b = np.triu_indices(n)
        assert modular_matrix(np.column_stack((A, A[:, a]*A[:, b]))).rank() == n + len(a)
        print(f"{n}D centered isotropic fiber, linear and quadratic rank {n+len(a)}")


def lattice_cases(P):
    import sympy as sp
    from sympy.matrices.normalforms import hermite_normal_form
    for m in (1, 2):
        Q = projected_fiber(P, [0]*m)
        n = len(Q[0])
        check_moment(Q, m, {1: 196560, 2: 93150}[m], True)
        D = np.array([1] + [m]*(n-1))
        subset = np.random.default_rng(42).permutation(Q)[:40]
        H = hermite_normal_form(sp.Matrix(subset.T))
        assert H.shape == (n, n) and H.det() == 2**36
        for p in subset:
            # q and p-q are both minimum vectors.
            pairs = Q[Q@(p*D) == 16*m]
            assert modular_matrix(pairs).rank() == n
        print(f"{n}D full generation by 40 periods with spanning contact pairs")


def run():
    code = golay()
    for m in (1, 2, 3, 4):
        assert len([w for w in code if w % (1 << m) == 0]) == 2**(12-m)
    P = shell()
    lattice_cases(P)
    for n in (20, 22):
        if n == 20:
            marks = np.array([[0, 0, 0, 0], [2, 0, 0, 0], [1, 1, 1, 1], [1, 1, 1, -1]])
            Q = P[np.all(P[:, :4] == 0, axis=1), 4:].astype(np.int64)
            for x, y in combinations(marks, 2):
                assert np.sum((y-x)**2) == 4
                contacts = P[np.all(P[:, :4] == y-x, axis=1), 4:].astype(np.int64)
                check_moment(contacts, 1, 5120)
            S = P[np.all(P[:, :4] == [2, 0, 0, 0], axis=1), 4:].astype(np.int64)
            assert np.max(np.abs(S)) == 2
            assert np.all((S != 0).astype(np.int64).T @ (S != 0) > 0)
            m = 1
            det = 2**33
        else:
            Q = projected_fiber(P, [0, 0, 0])
            for mark in 2*np.eye(3, dtype=int):
                check_moment(projected_fiber(P, mark), 3, 20736)
            S = projected_fiber(P, [2, 0, 0])
            m = 3
            det = 3*2**34
        check_moment(S, m, {20: 5120, 22: 20736}[n], True)
        verify_frequencies(S, Q, m, det)


if __name__ == "__main__":
    run()

