"""Independent arithmetic for the order-4 and order-8 tests, without the discovery code.
Enumerate E8 residues in double Cartesian coordinates and lift to the prescribed phase.
Use explicit pairs of allowed levels and subset sums in the checkerboard calculation.
"""

from pathlib import Path
import lzma, json
from itertools import product, combinations_with_replacement
from collections import Counter
import math

folder = Path(__file__).parent


def read(name):
    return json.loads(lzma.decompress((folder / (name + ".json.xz")).read_bytes()))


def check16():
    rows = read("sixteen")
    pattern = {tuple(c): (s, t) for c, s, t in rows}
    assert len(pattern) == len(rows)
    profiles = cuts = minimum = 0
    for k in (8, 4, 2):
        for p in (1, 0):
            for d in combinations_with_replacement(range(p, k + 1, 2), 16):
                if all(a % 2 == 0 for a in d) and len({a // 2 % 2 for a in d}) == 1:
                    continue
                if p == 0 and k * (1 + sum(d) // 2 % 2) not in [4, 8]:
                    continue
                c = tuple(d.count(i) for i in range(k + 1))
                if c > c[::-1]:
                    continue
                s, t = pattern.pop(c)
                profiles += 1
                assert 21 * (sum(s) + sum(t)) < 2 * k * 10**8
                for vec, w in [(d, s), ([k - i for i in d], t)]:
                    n = k + (p != 0 or sum(i**2 for i in vec) % (8 * k) == 0)
                    # Sum capacity constraints against w. For each vacancy slot store
                    # the set of occupied phase levels with either incident direction.
                    a = [0] * (1 << n)
                    for shift in vec:
                        for j in range(2 * k):
                            slot = (j + (shift - p) // 2) % k
                            support = (1 << j) | (1 << ((j + shift) % (2 * k)))
                            a[support % len(a)] += w[slot]
                    for j in range(n):
                        b = 1 << j
                        for m in range(0, len(a), 2 * b):
                            for h in range(m, m + b):
                                a[h + b] += a[h]
                    # a[m] now counts slots entirely contained in m.
                    for m in range(len(a) - 1):
                        excess = a[-1] - a[m] - (n - m.bit_count()) * 10**8
                        assert excess >= 0
                        minimum = min(minimum, excess) if cuts else excess
                        cuts += 1
    assert not pattern
    print(
        "checkerboard profiles",
        profiles,
        "nonempty phase sets",
        cuts,
        "least scaled slack",
        minimum,
        flush=True,
    )


# The 8-dimensional test uses NumPy for integer arrays. All dot products here involve
# short vectors, except for proposed directions where the calculation uses Python ints.
def check8(stronger=False):
    import numpy as np

    pairs = []
    for rot in product([-2, 0, 2], repeat=8):
        if rot.count(0) == 6:
            pairs.append(rot)
    rr = np.array(pairs + [s for s in product([-1, 1], repeat=8) if s.count(-1) % 2 == 0])
    simple = np.array(
        [[1] + [-1] * 6 + [1], [2, 2] + [0] * 6]
        + [[0] * i + [-2, 2] + [0] * (6 - i) for i in range(6)]
    )
    roots = (rr @ simple.T) // 4
    assert len(rr) == 240
    G = simple @ simple.T // 4
    # Generate dominant representatives directly by intersecting the root strip
    # conditions, one simple coordinate at a time. Root coefficients are nonnegative
    # after orienting them by the sum of their simple coefficients.
    inv = np.rint(np.linalg.inv(G)).astype(int)
    assert np.array_equal(inv @ G, np.eye(8, dtype=int))
    C = roots @ inv
    pos = C[C.sum(1) > 0]
    assert (
        pos.shape == (120, 8) and pos.min() >= 0 and np.array_equal(pos @ simple, rr[C.sum(1) > 0])
    )

    def generate(k, a=()):
        residual = k - pos[:, : len(a)] @ np.array(a, dtype=int)
        if len(a) == 8:
            if any(i % 2 for i in a):
                yield tuple(map(int, np.array(a) @ inv @ simple))
            return
        col = pos[:, len(a)]
        top = (residual[col != 0] // col[col != 0]).min()
        for j in range(top + 1):
            yield from generate(k, a + (j,))

    Z = np.array([[(i >> j) & 1 for j in range(8)] for i in range(256)]) @ simple

    def key(mat):
        # Doubled coordinates modulo 2 E8. Differences must be all 0 or all 2
        # modulo four, with total 0 modulo eight.
        m = (mat - 2 * ((mat[..., 0:1] // 2) % 2)) % 4
        return (m @ (4 ** np.arange(8))) + 4**8 * (mat.sum(axis=-1) % 8)

    D = {v: i for i, v in enumerate(key(Z))}
    assert len(D) == 256
    neigh = np.array([[D[t] for t in row] for row in key(Z[:, None, :] + rr)])
    ledger = {(k, tuple(b), s): rows for k, b, s, rows in read("eight")}
    if stronger:
        ledger.update({(k, tuple(b), s): rows for k, b, s, rows in read("coupled/extra")})
    counter = minimum = 0
    for k in (4, 8):
        output = 0
        for b in generate(k):
            t = np.asarray(b)
            y = Z @ t // 4
            r = rr @ t // 4
            cycles = []
            for i in np.flatnonzero(r % k == 0):
                changed = Z - ((Z @ rr[i] // 4 - r[i] // k)[:, None]) * rr[i]
                cycles.append(np.array([D[j] for j in key(changed)]))
            orbit = np.arange(256)
            done = False
            while not done:
                q = orbit.copy()
                for f in cycles:
                    orbit = np.minimum(orbit, orbit[f])
                done = np.all(orbit == q)
            # Pick a root step generating all even changes.
            step = int(np.flatnonzero(r % 2)[0])
            stepinv = pow(int(r[step]), -1, k)
            special = k == 4 and b == (0, 0, 0, 0, 2, 2, 2, 6)
            charges = []
            for s in range(3 if stronger and special else 2):
                if s < 2:
                    rows = [[0, 0] + row for row in ledger.pop((k, b, s))]
                else:
                    rows = read("coupled/joint")
                credit = Counter()
                charge = 0
                for frozen, q0, code, h, proj, v, c in rows:
                    assert 0 <= frozen < 256 and 0 <= q0 < 2 * k and (y[frozen] + q0) % 2 == 0
                    a0 = int(orbit[frozen])
                    assert 0 <= code < 256 and 0 <= h < 2 * k and c > 0
                    x = Z[code]
                    a = (k * (x @ x // 8) - x @ t // 4 - h) % (2 * k)
                    assert a % 2 == 0
                    x = x + 2 * rr[step] * (int(a // 2) * stepinv % k)
                    points = np.r_[x[None], x + rr]
                    labels = orbit[[D[j] for j in key(points)]]
                    phase = (k * ((points * points).sum(1) // 8) - points @ t // 4) % (2 * k)
                    assert phase[0] == h and labels[0] == orbit[code]
                    assert np.all(labels[1:] == orbit[neigh[code]])
                    assert proj in (0, 1) and len(v) == 8
                    den = sum(i * i for i in v) if proj else 1
                    assert den > 0
                    charge += den * c
                    credit[a0, q0, int(labels[0]), h] += 16 * den * c
                    for l, p, u in zip(labels[1:], phase[1:], rr.tolist()):
                        dot = sum(i * j for i, j in zip(u, v))
                        val = 2 * max(dot, 0) ** 2 if proj else (2 if dot > 0 else int(dot == 0))
                        credit[a0, q0, int(l), int(p)] += val * c
                if s == 2:
                    dims = Counter(orbit)
                    codes = [(int(r), p) for r in dims for p in range(8) if (y[r] + p) % 2 == 0]
                    tot = 0
                    for a, p in codes:
                        for z, q in codes:
                            if (p + q + 3) % 8 > 4:
                                continue
                            m = dims[a] * dims[z]
                            assert credit[a, p, z, q] + credit[z, q, a, p] >= 2 * m * 10**9
                            tot += m
                    assert tot == 655360
                    assert 50 * 256 * charge < 39 * 1024**2 * 10**9
                    print("joint E8 rows", len(rows), "cost", charge)
                    continue
                charges.append(charge)
                counter += len(rows)
                assert charge * 5 < 4 * k * 10**9
                for mask, dim in Counter(orbit).items():
                    for p in range(-s, k + 1 - s):
                        if (y[mask] + p) % 2:
                            continue
                        gap = credit[0, 0, int(mask), p % (2 * k)] - int(dim) * 10**9
                        assert gap >= 0
                        minimum = gap if output == 0 and k == 4 else min(gap, minimum)
                        output += 1
            if stronger:
                norm = int(t @ t) // 4
                limit = 39 * k * 10**9
                assert len(charges) == 2 and 50 * charges[1] < limit
                if k == 8 or norm % 8 == 0:
                    assert 50 * max(charges) < limit
                if not special:
                    assert 25 * sum(charges) < limit
        print("order", k, "covered orbit and phase classes", output, flush=True)
    assert not ledger
    print("E8 constraints", counter, "least scaled slack", minimum, flush=True)


if __name__ == "__main__":
    check16()
    check8()
