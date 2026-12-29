"""Independent check of the double cover. Direct averages, no Walsh transforms."""

from collections import Counter
import numpy as np


def load(file):
    values = np.loadtxt(file, dtype=np.int64)
    assert np.max(np.abs(values)) < 4000000
    data = {(s, b): tuple(v) for s, b, *v in values.tolist()}
    assert len(data) == len(values)
    return data


word = np.arange(65536, dtype=np.int64)
count = np.array([i.bit_count() for i in range(65536)])
sgn = 1 - 2 * (count % 2)
# Inverse cyclic rotation, then shear and translation.
labels = np.arange(16)
perm = np.array(
    [
        ((word[:, None] >> g) & 1) @ (1 << labels)
        for g in [labels // 2 + 8 * (labels % 2), labels ^ (2 * (labels % 2)), labels ^ 1]
    ]
)
checks = [65535, 0xAAAA, 0xCCCC, 0xF0F0, 0xFF00]
C = np.all(sgn[word[:, None] & checks] == 1, axis=1)
assert C.sum() == 2048
odd = word[C & (count % 4 == 2)]
assert len(odd) == 896


def orbit(p, b):
    v = [(p, b)]
    marked = set(v)
    for s, t in v:
        for f in perm:
            x = (int(f[s]), int(f[t]))
            if x not in marked:
                marked.add(x)
                v.append(x)
    return np.array(v, dtype=np.int64).T


def table():
    mass = load("affine.txt")
    lift = load("lift.txt")
    assert set(lift) <= set(mass)
    seen = set()
    terms = []
    for p, b in mass:
        s, t = orbit(p, b)
        assert np.all(C[s]) and np.all(s & t == 0)
        pairs = set(zip(s.tolist(), t.tolist()))
        assert not pairs & seen
        seen.update(pairs)
        a, c, d = mass[p, b]
        v, w, h, j = lift.get((p, b), (0,) * 4)
        assert not b or not w
        if p == b == 0:
            assert v == 31744 and a == 32768 and d == 16384
        else:
            assert w <= 0
            if count[p] + 4 * count[b] >= 8:
                assert v <= 0 and h <= 0
                if b == 65535:
                    assert d == 16384
                else:
                    assert a <= 0
                    if count[p] + 4 * count[65535 ^ p ^ b] >= 8:
                        assert j <= 0 and c <= 0 and d <= 0
        terms.append((s, t, np.array([v + w, h, j, a, c, d], dtype=np.int64), v - w))
    assert len(seen) == 23147
    return terms


def new(terms):
    # All choices of signs of cosines. Each such value occurs 2^11 times on the cover.
    vals = np.full(65536, -8 * 71680, dtype=np.int64)
    for s, t, z, r in terms:
        if np.any(t):
            continue
        d = len(s) << int(count[s[0]] // 2)
        assert 71680 % d == 0
        for p in s:
            vals += sgn[word & p] * (int(r) * (71680 // d))
    assert min(vals) > 0
    print("minimum at scale 71680", int(min(vals)))


def ordinary(terms):
    # The twos in a character can be taken disjoint from its odd positions up to sign.
    # Generate every such choice modulo the kernel, using no basis of C.
    A = np.array([0], dtype=np.int64)
    for p in checks:
        A = np.concatenate((A, A ^ p))
    seen = set()
    minimum = [10**45] * 3
    total = Counter()
    for k in range(65536):
        if k in seen:
            continue
        orb = orbit(k, 0)[0]
        seen.update(orb.tolist())
        l = word[word & k == 0]
        aa = np.unique(A & (65535 ^ k))
        l = l[np.all(l[:, None] <= (l[:, None] ^ aa), axis=1)]
        mult = len(orb) * len(aa) * (1 << int(count[k]))
        mat = np.zeros((len(l), 6), dtype=np.int64)
        if not k:
            mat -= 13440 * sgn[l[:, None] & odd].sum(axis=1)[:, None]
            mat[0] -= 13440 * 128 * 32768
        if not C[k]:
            mat -= 13440 * 8
        for s, t, z, r in terms:
            assert 13440 % len(s) == 0
            ok = s & k == 0
            sign = sgn[k & t[ok]]
            val = sgn[l[:, None] & s[ok]] @ sign
            mat += val[:, None] * (z * (13440 // len(s)))
        for a, b, c, e, f, g in mat.tolist():
            total["represented"] += mult
            total["tested"] += 1
            q = a * e - b * b
            assert a > 0 and q > 0
            minimum[0] = min(a, minimum[0])
            minimum[1] = min(q, minimum[1])
            if sgn[k] == -1:
                continue
            val = a * (e * g - f * f) - b * (b * g - c * f) + c * (b * f - c * e)
            assert val >= 0
            if val:
                minimum[2] = min(val, minimum[2])
            else:
                total["singular"] += mult
                assert not (c or f or g)
    assert total["represented"] == 2**32
    print(
        "ordinary representatives, distinct characters, singular",
        total["tested"],
        total["represented"] // 32,
        total["singular"] // 32,
    )
    print("minima at scale 13440", *minimum)


if __name__ == "__main__":
    assert __debug__
    data = table()
    new(data)
    ordinary(data)
