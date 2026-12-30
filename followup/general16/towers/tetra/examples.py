"""Exact example and moment checks for tetra.tex. Standard library only."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations as choose, product
from math import comb


def words():
    # Build by enumerating the five check bits.
    h = [0]
    for i in range(16):
        h += [s ^ (16 + i) for s in h]
    return {i for i, t in enumerate(h) if t == 0}


def switch(c):
    # Select an entire component in the graph using the first two bits.
    link = [v for v in c if v.bit_count() == 4 and v & 3 == 3]
    adj = {0}
    for v in link:
        adj |= {w ^ v for w in adj}
    assert len(adj) == 128
    d = adj | {v ^ 3 for v in c - adj}
    assert any(x ^ y not in d for x in d for y in d)
    return d


def axes_and_blocks(blocks):
    assert len(blocks) == 140
    triples = Counter()
    for b in blocks:
        q = [i for i in range(16) if b >> i & 1]
        triples.update(choose(q, 3))
    assert set(triples.values()) == {1} and len(triples) == comb(16, 3)
    for plane in choose(range(16), 3):
        m = sum(1 << j for j in plane)
        cnt = Counter(4 - (m & b).bit_count() for b in blocks)
        a, c, b, t, h = 6, 8 * cnt[1], 4 * cnt[2], 2 * cnt[3], cnt[4]
        assert [a, c, b, t, h] == [6, 8, 72, 132, 55]
        assert a + 2 * c + 4 * b + 8 * t + 16 * h == 2246
    return True


def full(c):
    assert 0 in c and len(c) == 2048
    adj = Counter(w ^ (1 << i) for w in c for i in range(16))
    assert all(w.bit_count() % 2 == 1 and k == 1 for w, k in adj.items())
    assert all((65535 ^ w) in c for w in c)
    # Exact Walsh transform in place.
    a = [int(i in c) for i in range(65536)]
    for j in range(16):
        b = 1 << j
        for i in range(65536):
            if i & b == 0:
                a[i], a[i + b] = a[i] + a[i + b], a[i] - a[i + b]
    assert {i.bit_count() for i, v in enumerate(a) if v} == {0, 8, 16}

    systems = {frozenset(x ^ y for y in c if (x ^ y).bit_count() == 4) for x in c}
    assert all(axes_and_blocks(blocks) for blocks in systems)
    print("different systems", len(systems), "free-coordinate choices", comb(16, 3))
    # Check every half-odd incidence at the last three coordinates.
    idx = {v & 8191: v >> 13 for v in c}
    assert len(idx) == 2048
    for v in range(8192):
        ys = [idx[v ^ (1 << i)] for i in range(13) if v ^ (1 << i) in idx]
        if v in idx:
            assert ys == [7 ^ idx[v]]
        else:
            assert len(ys) == 4 and all((x ^ y).bit_count() == 2 for x, y in choose(ys, 2))

    # Each puncture is a perfect code. Deleting any one word therefore
    # uncovers exactly the vertices in its ball.
    for j in range(16):
        m = 65535 ^ (1 << j)
        balls = Counter((x ^ e) & m for x in c for e in [0] + [1 << i for i in range(16) if i != j])
        assert len(balls) == 32768 and set(balls.values()) == {1}
    print("all half-odd incidence counts and punctures pass")


def moments():
    for orders, tot in zip(
        [(2,), (4,), (2, 2), (6,), (4, 2), (2, 2, 2)], [1080, 720, 240, 720, 144, 48]
    ):
        k = len(orders)
        inc = comb(16 - k, 3 - k) // (4 - k)
        assert inc in (35, 7, 1)
        axes = 0 if k > 1 else 2 ** (orders[0] + 1)
        assert axes + 16 * inc + 2048 // 2 ** sum(orders) == tot
    moments = [Q(1), Q(1, 4), Q(1, 6), Q(1, 6)]
    a = Q(1, 9)
    assert (
        4320 * (moments[3] - (1 + 2 * a) * moments[2] + (2 * a + a * a) * moments[1] - a * a) == 40
    )
    assert 4 * (3 - a) ** 2 < 40

    def mark(z):
        return Q(z * (z + 2) * (z * z - 1), 24)

    assert 4320 * (16 * moments[2] - 4 * moments[1]) / 24 - mark(4) - mark(-4) == 280
    print("uniqueness moments pass")


if __name__ == "__main__":
    assert __debug__
    moments()
    linear = words()
    full(linear)
    full(switch(linear))
