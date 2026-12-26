"""Finite statements for line14.md. Requires NumPy. Uses exact integers and fractions."""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, permutations, islice
from math import comb
import numpy as np

I = np.int64
EDGES = tuple(combinations(range(5), 2))
CUTS = np.array([[int((i in s) != (j in s)) for i, j in EDGES]
                 for s in EDGES], dtype=I)
RELABEL = [[EDGES.index(tuple(sorted((p[i], p[j])))) for i, j in EDGES]
           for p in permutations(range(5))]
WEAK = [
    (0, 0, 0, 0, 1, 1, 1, 1, 1, 1),
    (0, 1, 1, 1, 1, 1, 1, 1, 1, 4),
    (1, 1, 0, 1, 0, 1, 1, 1, 1, 1),
    (1, 1, 1, 0, 1, 1, 3, 1, 2, 2),
]
STRONG = [
    (0, 0, 0, 0, 1, 1, 1, 1, 1, 1),
    (2, 2, 8, 4, 10, 5, 9, 5, 9, 18),
    (1, 1, 0, 2, 0, 1, 2, 1, 2, 2),
    (2, 3, 3, 0, 3, 3, 8, 8, 5, 5),
    (1, 1, 1, 1, 1, 1, 1, 1, 1, 3),
    (1, 1, 1, 1, 0, 2, 1, 1, 2, 2),
]
# 100 C, 1000 m0 and the last eight values of 10000 f(k/20).
ROWS = [
    (400, 797, [4260, 5000, 6050, 7300, 8200, 8950, 9500, 10000]),
    (380, 807, [4260, 5000, 6000, 7210, 8200, 8900, 9500, 10000]),
    (367, 813, [4260, 4950, 5950, 7120, 8250, 8900, 9500, 10000]),
    (350, 822, [4260, 4950, 5890, 7000, 8250, 8900, 9500, 10000]),
]


def psi(t):
    x = t * (1 - t)
    return 60*x / (21 + 16*x)


def scalar_check(c100, m1000, values):
    C = F(c100, 100)
    m0 = F(m1000, 1000)
    assert 60*(1-m0) > C*m0*(7-4*m0)
    knots = [F(k, 20) for k in range(21)]
    val = [F(int(x), 10000) for x in values]
    for t, f in zip(knots, val):
        assert t*t <= f <= t
        if t <= F(19, 20):
            assert f-t*t >= (t*t-F(14, 5)/C*psi(t))/20
    # On a slab [L,U] take alpha constant and beta fixed using m=L.
    for j in range(m1000, 950):
        L, U = F(j, 1000), F(j+1, 1000)
        lower, upper = 4*(1-L)/(3+4*L), F(100)
        k = (j+1)//50
        end = val[k] + (20*U-k)*(val[k+1]-val[k])
        for t, f in list(zip(knots[:k+1], val[:k+1])) + [(U, end)]:
            # Need alpha * coefficient <= right.
            coefficient = t*t - (3+4*L)*psi(t)/C
            right = f - t*t - 4*(1-L)*psi(t)/C
            if coefficient > 0:
                upper = min(upper, right / coefficient)
            elif coefficient < 0:
                lower = max(lower, right / coefficient)
            else:
                assert right >= 0
        assert lower <= upper, (j, lower, upper)


def weights(templates):
    assert all(0 <= v <= 18 for t in templates for v in t)
    ordered = []
    for t in templates:
        ordered.extend(sorted(set(tuple(t[k] for k in p) for p in RELABEL)))
    W = np.array(ordered, dtype=I)
    assert np.min(CUTS @ W.T) > 0
    return W


def count_check(W):
    """Check all multisets of fourteen balanced cuts."""
    count = 0
    batches = combinations_with_replacement(range(10), 14)
    while True:
        batch = list(islice(batches, 16384))
        if not batch:
            break
        count += len(batch)
        x = CUTS[np.array(batch, dtype=I)].sum(axis=1) - 8
        for start in range(0, len(W), 12):
            if not len(x):
                break
            x = x[(x @ W[start:start+12].T > 0).all(axis=1)]
        assert not len(x), x[0]
    assert count == comb(23, 9)
    print("Weights", len(W), "multisets", count, flush=True)


def circle_mesh():
    # The first phase is 0. Store all sorted remaining phases on the grid.
    x = np.array(list(combinations_with_replacement(range(41), 4)), dtype=I)
    full = np.column_stack([np.zeros(len(x), dtype=I), x])
    u = np.column_stack([full[:, j]-full[:, i] for i, j in EDGES])
    distances = np.minimum(u, 40-u)
    # Index the vertices using base 41.
    unit = 41 ** np.arange(4, dtype=I)
    keys = x @ unit
    lookup = np.full(41**4, -1, dtype=I)
    lookup[keys] = np.arange(len(x), dtype=I)
    corners = keys[x[:, -1] < 40]
    chains = []
    for perm in permutations(range(4)):
        offsets = np.concatenate(([0], np.cumsum(unit[list(perm)])))
        ids = lookup[corners[:, None] + offsets[None, :]]
        chains.append(ids[(ids >= 0).all(axis=1)].astype(np.int32))
    simplices = np.vstack(chains)
    assert len(simplices) == 40**4
    return distances, simplices


def surplus(distances):
    # Lower bounds on 6 - sum(w) - max(psi) at each lattice vertex.
    scale = 10**8
    t = np.arange(21, dtype=I)
    def ceildiv(a, b):
        return (a+b-1)//b
    w = ceildiv(scale*7*t*t, 20*(60+4*t))
    x = t*(20-t)
    p = ceildiv(scale*60*x, 21*400+16*x)
    result = 6*scale - w[distances].sum(axis=1) - p[distances].max(axis=1)
    return result, scale


def two_cuts(values, targets):
    """Prove coverage by one or two of the candidate cut regions."""
    candidates = []
    for target in targets:
        rows = (values-target).T
        if not (rows > 0).any():
            return True
        if (rows > 0).all(axis=1).any():
            continue
        rows = rows[rows.max(axis=1) > 0]
        candidates.append(rows[np.argsort(-rows.max(axis=1))])

    def incompatible(a, b):
        for j in np.nonzero(a > 0)[0]:
            if b[j] <= 0 and np.all(a[j]*b <= b[j]*a):
                return True
        return False

    for A, B in combinations(candidates, 2):
        if all(incompatible(a, b) for a in A for b in B):
            return True
    return False


def split(values, targets):
    # Replace opposite endpoints in the two sub-simplices by their midpoint.
    for i, j in combinations(range(5), 2):
        first, second = 2*values, 2*values
        first[i] = second[j] = values[i] + values[j]
        if two_cuts(first, 2*targets) and two_cuts(second, 2*targets):
            return True
    return False


def rounding_check(W, f, distances, simplices, loss, scale, gamma):
    costs = f[distances]
    targets = 10000 * CUTS @ W.T
    mask = np.zeros(len(costs), dtype=I)
    for start in range(0, len(costs), 4096):
        scores = costs[start:start+4096] @ W.T
        for i, target in enumerate(targets):
            mask[start:start+4096] |= (scores <= target).all(axis=1).astype(I) << i
    unresolved = simplices[np.bitwise_and.reduce(mask[simplices], axis=1) == 0]
    nloss = nsplit = ntwo = 0
    for ids in unresolved:
        # gamma in hundredths, with 1/250 reserved for interpolation.
        if gamma is not None and 1000*loss[ids].min() >= (10*gamma+4)*scale:
            nloss += 1
            continue
        values = costs[ids] @ W.T
        if two_cuts(values, targets):
            ntwo += 1
            continue
        assert split(values, targets), (ids, distances[ids])
        nsplit += 1
    print("Single cut", len(simplices)-len(unresolved), "surplus", nloss,
          "two cuts", ntwo, "split", nsplit, flush=True)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are active")
    banks = [weights(WEAK), weights(STRONG)]
    for W in banks:
        count_check(W)
    distances, simplices = circle_mesh()
    loss, scale = surplus(distances)
    print("Vertices", len(distances), "simplices", len(simplices), flush=True)
    for i, (c, m, tail) in enumerate(ROWS):
        f = np.array([25*k*k for k in range(13)] + tail, dtype=I)
        scalar_check(c, m, f)
        gamma = 400-ROWS[i+1][0] if i+1 < len(ROWS) else None
        print("Scalar row", i+1, "verified", flush=True)
        rounding_check(banks[int(i != 0)], f, distances, simplices, loss, scale, gamma)


if __name__ == "__main__":
    main()
