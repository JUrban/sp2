"""Independent arithmetic checks. No proof step relies on this script."""

from fractions import Fraction as F
from functools import reduce
from itertools import combinations, product
from operator import xor

import numpy as np


def star():
    # Coordinates are doubled. H has even sum and its odd positions xor to 0.
    for i, s in product(range(16), (-4, 4)):
        x = [0] * 16
        x[i] = s
        yield x
    for supp in combinations(range(16), 4):
        if reduce(xor, supp):
            continue
        for signs in product((-2, 2), repeat=4):
            x = [0] * 16
            for i, s in zip(supp, signs):
                x[i] = s
            yield x
    for mask in range(1 << 16):
        if mask.bit_count() & 1:
            continue
        if reduce(xor, [i for i in range(16) if mask >> i & 1], 0):
            continue
        yield [1 - 2 * (mask >> i & 1) for i in range(16)]


def moments():
    roots = np.array(list(star()), dtype=np.int64)
    assert roots.shape == (4320, 16)
    assert len(set(map(tuple, roots))) == 4320
    assert np.all((roots**2).sum(axis=1) == 16)
    identity = np.eye(16, dtype=np.int64)
    walsh = np.array(
        [[(-1) ** (i & j).bit_count() for j in range(16)] for i in range(16)],
        dtype=np.int64,
    )
    rng = np.random.default_rng(16)
    count = 0
    for i in range(4):
        U = 4 * identity if i == 0 else walsh
        if i >= 2:
            U = U[rng.permutation(16), :] * rng.choice([-1, 1], (16, 1))
        assert np.all(U.T @ U == 16 * identity)
        q = roots @ U  # transformed roots times 8
        assert np.max(abs(q)) <= 16
        # The largest scalar entry before the sum is at most 16**6.
        assert 90 * len(q) * 16**6 < 2**63
        Z = q[:, 0] ** 2
        scale = len(q) * 8**6
        for m in range(1, 16):
            S = np.sum(q[:, 1 : m + 1] ** 2, axis=1)
            T = np.diag([0] + [1] * m + [0] * (15 - m))
            zz = np.diag([1] + [0] * 15)
            first = q.T @ ((S * S)[:, None] * q)
            second = q.T @ ((S * Z)[:, None] * q)
            assert np.all(90 * first == scale * (m + 2) * (m * identity + 4 * T))
            assert np.all(90 * second == scale * (m * identity + 2 * T + 2 * m * zz))
            count += 2
    print("contact lines", len(q) // 2, "sixth moment matrices", count)
    assert F(20, 17) ** 17 < 16  # gamma(16) > 17/2
    assert 2 * 5521 * 5324 * F(482, 1000) < (5324 - F(482, 1000)) ** 2


def two_copy(lam):
    # Test the gain identity on a finite cyclic kernel with a zero subgroup.
    order = 84
    X = set(range(0, order, 4))
    D = {0, 4, 8, 12}
    A = {0: F(1), 5: F(1, 2), 10: F(5, 4)}
    shift = 40
    Dt = {(x + shift) % order for x in D}
    At = {(p + shift) % order: b for p, b in A.items()}
    assert D.isdisjoint(Dt)

    def K(z):
        d = min(z % order, (-z) % order)
        return F(0) if d % 4 == 0 else F(1, (1 + d) ** 2)

    def L(x):
        return sum(b * K(x - p) for p, b in A.items())

    def H(t):
        return max(F(0), 1 + lam * t) ** 2 - 1

    def direct(missing, added):
        b = dict(added)
        for x in X - missing:
            field = sum(v * K(x - p) for p, v in added.items())
            b[x] = max(F(0), 1 + lam * field)
        linear = sum(2 * v - v * v for v in b.values())
        interaction = sum(v * w * K(x - y) for x, v in b.items() for y, w in b.items())
        return linear + lam * interaction - len(X)

    delta = direct(D | Dt, A | At) - 2 * direct(D, A)
    old = X - D - Dt
    cross = 2 * lam * sum(v * w * K(x - y) for x, v in A.items() for y, w in At.items())
    mix = sum(H(L(x) + L(x - shift)) - H(L(x)) - H(L(x - shift)) for x in old)
    assert mix >= 0
    loss = sum(H(L(x - shift)) + H(L(x + shift)) for x in D)
    assert delta == cross + mix - loss
    clipped = sum(1 + lam * L(x) < 0 for x in X - D)
    assert all(1 + lam * L(x + s) >= 0 for x in D for s in (-shift, shift))
    nu = {x: A.get(x, F(0)) - int(x in D) for x in set(A) | D}
    signed = (
        2
        * lam
        * sum(v * w * K(x - y - shift) for x, v in nu.items() for y, w in nu.items())
    )
    squares = lam**2 * sum(L(x + s) ** 2 for x in D for s in (-shift, shift))
    assert delta == signed + mix - squares
    print("two copies", "lambda", lam, "clipped", clipped, "two identities OK")
    return clipped


if __name__ == "__main__":
    assert __debug__
    moments()
    assert (
        sum(
            two_copy(a)
            for a in (F(-100), F(-7), F(-1, 3), F(0), F(1), F(128, 45), F(4))
        )
        > 0
    )
