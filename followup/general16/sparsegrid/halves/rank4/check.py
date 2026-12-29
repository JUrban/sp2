"""An integer replay on the four independent inner roots. Needs NumPy."""

from itertools import product, combinations
import json
import lzma
from pathlib import Path
import numpy as np


def require(test):
    if not test:
        raise ArithmeticError("verification failed")


I = np.eye(16, dtype=np.int64)
J = np.arange(16)
BITS = np.array([1, 2, 4, 8])
F = ((J[:, None] & BITS) != 0).astype(np.int64)
BASIS = [1, 2, 4, 128]


def shells():
    # Coordinates are doubled.
    inn = []
    out = []
    for i, j in combinations(range(16), 2):
        for a, b in product((-2, 2), repeat=2):
            inn.append(a * I[i] + b * I[j])
    U = np.array(list(product((-1, 1), repeat=8)), dtype=np.int64)
    for h in range(1, 16):
        for c in [0, 1]:
            ix = [j for j in range(16) if (h & j).bit_count() % 2 == c]
            H = U @ I[ix]
            even = ((U < 0).sum(axis=1) % 2) == 0
            inn.extend(H[even])
            for j in set(range(16)) - set(ix):
                for a in [-2, 2]:
                    out.extend(H[~even] + a * I[j])
    require(len(inn) == 4320 and len(out) == 61440)
    return np.array(inn), np.array(out)


def label(V):
    f = (V[:, BITS] - V[:, 0, None]) % 2
    b = (V // 2) @ F % 2
    return (16 * f + b) @ BITS


def grid(V):
    # Check that all rows are in the doubled grid.
    linear = V[:, BITS] - V[:, 0, None]
    return np.all((V - V[:, 0, None] - linear @ F.T) % 2 == 0) and np.all(
        (V // 2).sum(axis=1) % 2 == 0
    )


def change(A):
    require(A.shape == (16, 16) and A.min() >= -4 and A.max() <= 4)
    require(np.array_equal(A @ A.T, 16 * I))
    # It suffices to check a generating set instead of the two entire shells.
    Z = np.vstack((2 * (I[1:] - I[0]), 4 * I[0], np.ones(16, dtype=np.int64), F.T))
    V = Z @ A
    require(np.all(V % 4 == 0) and grid(V // 4))


def transforms():
    yield 4 * I[J ^ 8]
    for part in (J < 8, J >= 8):
        yield 4 * I * np.where(part, -1, 1)
        for t in (1, 2, 4):
            yield 4 * I[np.where(part, J ^ t, J)]
            yield 4 * I * np.where(part & ((J & t) != 0), -1, 1)

    def swap(a, b):
        return I[np.where(((J & a) > 0) == ((J & b) > 0), J, J ^ a ^ b)]

    yield 4 * swap(1, 2)
    yield 4 * swap(2, 4)
    W = np.array(
        [
            [(-1) ** ((j & k & 6).bit_count()) if ((j ^ k) & 9) == 0 else 0 for k in range(16)]
            for j in range(16)
        ],
        dtype=np.int64,
    )
    yield 2 * W @ swap(2, 4)


def orbit_check(roots, blocks):
    # Pack the four choices of one root per label in a 20-bit index.
    L = label(roots)
    X = np.stack([roots[L == q] for q in BASIS])
    require(X.shape == (4, 32, 16))
    masks = np.arange(1 << 20, dtype=np.int32)
    positions = [(masks >> (5 * i)) & 31 for i in range(4)]
    legal = np.ones(len(masks), bool)
    for i, j in combinations(range(4), 2):
        legal &= (X[i] @ X[j].T)[positions[i], positions[j]] <= 0
    print("admissible tuples", np.sum(legal))
    lookup = {}
    for i in range(4):
        for j, x in enumerate(X[i]):
            lookup[tuple(x)] = j << (5 * i)
    actions = []
    for M in transforms():
        change(M)
        B = []
        perm = []
        for i in range(4):
            w = X[i] @ M
            require(np.all(w % 4 == 0))
            im = w // 4
            q = np.unique(label(im))
            require(len(q) == 1 and q[0] in BASIS)
            perm.append(q[0])
            B.append([lookup[tuple(x)] for x in im])
        require(sorted(perm) == BASIS)
        actions.append(B)
    A = np.array(actions, dtype=np.int32)
    covered = np.zeros_like(legal)
    for P, _ in blocks:
        P = np.array(P, dtype=np.int64)
        require(P.shape == (4, 16) and sorted(label(P)) == BASIS)
        start = sum(lookup[tuple(x)] for x in P)
        require(legal[start] and not covered[start])
        todo = np.array([start], dtype=np.int32)
        covered[start] = True
        count = 1
        while len(todo):
            nxt = sum(A[:, i, (todo >> (5 * i)) & 31] for i in range(4))
            todo = np.unique(nxt[~covered[nxt]])
            covered[todo] = True
            count += len(todo)
        print("orbit", count)
    require(np.array_equal(covered, legal))
    print("full coverage")


def replay(k, outer, P, charts):
    Q = np.array(P, dtype=np.int64)
    cand = outer[np.all(np.isin(outer @ Q.T, [-6, -4, -2, 2]), axis=1)]
    scale = 10**8
    earned = np.zeros(len(cand), dtype=np.int64)
    total = 0
    count = 0
    for A, rows in charts:
        M = np.array(A, dtype=np.int64)
        change(M)
        U = cand @ M // 4
        R = Q @ M // 4
        for axis, kind, w in rows:
            require(type(axis) is int and 1 <= abs(axis) <= 16)
            require(type(kind) is int and type(w) is int and 0 < w <= 100 * scale)
            i = abs(axis) - 1
            sign = 1 if axis > 0 else -1
            ix = np.where(U[:, i] == 2 * sign)[0]
            endpoints = R[R[:, i] == 2 * sign]
            require(len(endpoints) <= 2)
            cap = 16 - 8 * len(endpoints)
            if kind == 0:
                v = 1
            elif 1 <= abs(kind) <= 16:
                j = abs(kind) - 1
                require(j != i)
                s = 1 if kind > 0 else -1
                cap -= 4 * s * int(endpoints[:, j].sum())
                v = 1 + s * U[ix, j]
            else:
                j = kind - 20
                require(0 <= j < 4 and R[j, i] == sign)
                v = 1 + (U[ix] @ R[j] == -2)
            require(0 <= cap <= 16 and np.all((0 <= np.asarray(v)) & (np.asarray(v) <= 2)))
            count += 1
            require(count <= 5000)
            total += w * cap
            earned[ix] += w * v
    missing = int(np.maximum(scale - earned, 0).sum())
    upper = total + missing
    print(
        k,
        "candidates",
        len(cand),
        "terms",
        count,
        "cost",
        total,
        "uncovered",
        missing,
        "ceiling",
        upper,
    )
    require(upper < 449 * scale)


if __name__ == "__main__":
    with lzma.open(Path(__file__).with_name("witness.xz"), "rt") as src:
        blocks = json.load(src)
    inn, out = shells()
    orbit_check(inn, blocks)
    for k, item in enumerate(blocks):
        replay(k, out, *item)
    print("PASS. At most 448 outer points.")
