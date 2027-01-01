"""Exhaustive or interrupted test of the digit bound on two binary planes.

In the split plane a vector of odd norm is a unit for componentwise
multiplication. In the other use multiplication in Z[t]/(t^2-t+1) with
norm x^2+xy+y^2. Normalize a cross pair of least allowed positive odd
norm r to 0,1. The form becomes r Q. Negate the form first for the
other band. Reflect the second side in 1, so that both contain 0.

Each prefix x on either side has a unique bit for Q(1-x) in [0,q]
at the last digit, q=2^j. All other last bits are immaterial.
This code checks every r, whether represented or not.
"""

from argparse import ArgumentParser

import sys

import numpy as np


def low(i):
    return i & -i


def elements(x):
    while x:
        b = low(x)
        yield b.bit_length() - 1
        x ^= b


def masks(a):
    return [int.from_bytes(row, "little") for row in np.packbits(a, axis=1, bitorder="little")]


def tables(q, r, split):
    one = np.array([1, int(split)], dtype=np.int64)

    def Q(v):
        x, y = v[..., 0], v[..., 1]
        z = x * y if split else x * x + x * y + y * y
        return r * z % (2 * q)

    a = np.arange(0, q, 2, dtype=np.int64)
    x = np.array(np.meshgrid(a, a, indexing="ij")).reshape(2, -1).T
    # Toggle one bit of odd polar product with one.
    x[:, 1] += q * (Q(one - x) > q)
    x = x[(Q(one - x) >= r) & (Q(x) <= q)]
    assert (Q(one - x) <= q).all()
    same = Q(x[:, None, :] - x)
    cross = Q(x[:, None, :] + x - one)
    return x, masks((same <= q) & ~np.eye(len(x), dtype=bool)), masks((r <= cross) & (cross <= q))


def color(mask, neighbors):
    k = 0
    while mask:
        k += 1
        c = mask
        while c:
            b = low(c)
            mask ^= b
            c ^= b
            c &= ~neighbors[b.bit_length() - 1]
    return k


def check(j, split, r, limit):
    q = 1 << j
    target = q * q // 4
    x, g, h = tables(q, r, split)
    best = 0
    witness = None
    nodes = 0

    def dfs(i, a, k, b):
        nonlocal nodes, best, witness
        nodes += 1
        if limit and nodes > limit:
            raise TimeoutError
        m = i.bit_count()
        n = k.bit_count()
        if m * n > best:
            best = m * n
            witness = (i, k)
            if best > target:
                return True
        if (m + a.bit_count()) * (n + b.bit_count()) <= target:
            return False
        p = color(a, g)
        l = color(b, g)
        if (m + p) * (n + l) <= target:
            return False
        # Branch on the side less full compared with its upper bound.
        if p * n < l * m:
            return dfs(k, b, i, a)
        if not a:
            return False
        z = min(elements(a), key=lambda u: (g[u] & a).bit_count() + (h[u] & b).bit_count())
        bit = 1 << z
        return dfs(i | bit, a & g[z], k, b & h[z]) or dfs(i, a ^ bit, k, b)

    assert g[0] + 1 == h[0] == (1 << len(x)) - 1
    sys.setrecursionlimit(max(sys.getrecursionlimit(), 5 * len(x) + 10))
    try:
        found = dfs(1, g[0], 1, g[0])
    except TimeoutError:
        found = None
    print(
        j,
        "split" if split else "field",
        r,
        len(x),
        nodes,
        best,
        target,
        "FAIL" if found else "limit" if found is None else "ok",
        flush=True,
    )
    if found:
        for i in witness:
            print(x[list(elements(i))].tolist())
    return found


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument("j", type=int)
    p.add_argument("--limit", type=int, default=200000)
    p.add_argument("--r", type=int)
    p.add_argument("--form", type=int, choices=[0, 1])
    opt = p.parse_args()
    for split in [opt.form] if opt.form is not None else range(2):
        for r in [opt.r] if opt.r else range(1, 1 << opt.j, 2):
            if check(opt.j, split, r, opt.limit):
                break
