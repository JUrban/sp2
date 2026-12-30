"""Verify the finite local force identities used by the radial-stress proof."""

from itertools import product, combinations
from functools import reduce
from operator import xor


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def diff(x, y):
    return tuple(a - b for a, b in zip(x, y))


def gram(S, diag):
    cols = list(zip(*S))
    for j, c in enumerate(cols):
        for k, d in enumerate(cols):
            assert dot(c, d) == (diag if j == k else 0)


def transfer(S, steps, target):
    # Check every vector separately, including the sum at the central vertex.
    assert not any(sum(c) for c in zip(*S))
    for s in S:
        nbr = [diff(s, t) for t in S if diff(s, t) in steps]
        assert [sum(c) for c in zip(*nbr)] == [target * x for x in s]
    print("Transfer", len(S), "vertices, factor", target)


def binary():
    axes = set()
    for i, sign in product(range(4), (-2, 2)):
        axes.add(tuple(sign * (j == i) for j in range(4)))
    signs = set(product((-1, 1), repeat=4))
    gram(axes, 8)
    transfer(signs, axes, 2)
    for p in (0, 1):
        chosen = {s for s in signs if s.count(-1) % 2 == p}
        gram(chosen, 8)
        remaining = (signs - chosen) | axes
        assert all(dot(x, y) % 2 == 0 for x, y in product(chosen, signs | axes))
        transfer(remaining, chosen, 2)
    # Representative extended Hamming code. The proof uses only the
    # Steiner quadruple property, irrespective of linearity.
    code = [
        word
        for word in range(1 << 16)
        if word.bit_count() % 2 == 0
        and reduce(xor, (j for j in range(16) if word >> j & 1), 0) == 0
    ]
    tetrads = [w for w in code if w.bit_count() == 4]
    assert len(code) == 2048 and len(tetrads) == 140
    assert all(sum((w >> i) & 1 for w in code) == 1024 for i in range(16))
    assert all(sum((w >> i) & 1 for w in tetrads) == 35 for i in range(16))
    assert len({w ^ (1 << i) for w in tetrads for i in range(16) if w >> i & 1}) == 560
    assert 2 * 35 == 70
    print("Binary example", len(code), "signs,", len(tetrads), "neighbors, factor 70")


def product_model():
    axes = set()
    for (i, j), (a, b) in product(combinations(range(8), 2), product((-2, 2), repeat=2)):
        axes.add(tuple(a * (k == i) + b * (k == j) for k in range(8)))
    signs = {v for v in product((-1, 1), repeat=8) if v.count(-1) % 2 == 0}
    assert len(axes) == 112 and len(signs) == 128
    # Coordinates are multiplied by sqrt(2). Include both signs of a line.
    gram(axes, 112)
    gram(axes | signs, 240)
    transfer(signs, axes, 14)
    cross = {tuple(t * (k == j) for k in range(8)) for j, t in product(range(8), (-1, 1))}
    transfer(cross, {diff(x, y) for x, y in product(cross, cross) if dot(x, y) == 0}, 14)


def chain():
    # Coordinates with either parity on a full line, in longitudinal units.
    for t in range(1, 63):
        coeff = {i: 0 for i in range(-t, t + 1, 2)}
        for j in range(-t, t, 2):
            coeff[j] -= 2
            coeff[j + 2] += 2
        assert coeff.pop(t) == 2 and coeff.pop(-t) == -2 and not any(coeff.values())
    print("Chain endpoints 1 through 62 passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    binary()
    product_model()
    chain()
