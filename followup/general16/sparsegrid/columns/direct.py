"""Independent spectral check. Enumerate the affine group and use direct character sums."""

from fractions import Fraction as F
import numpy as np

I = np.int64
scale = 268800
n = 65536
codes = np.arange(n, dtype=I)
wt = np.array([i.bit_count() for i in range(n)], dtype=I)
bits = np.arange(16, dtype=I)
powers = 1 << bits


def points(x):
    return bits[(x >> bits & 1) != 0]


def words():
    st = np.flatnonzero(wt % 2 == 0)
    sel = np.bitwise_xor.reduce(np.where((st[:, None] >> bits) & 1, bits, 0), axis=1) == 0
    return st[sel]


def linear():
    maps = np.zeros((1, 1), dtype=I)
    for _ in range(4):
        r, i = np.where(np.all(maps[:, :, None] != bits[None, None, :], axis=1))
        maps = np.concatenate((maps[r], maps[r] ^ i[:, None]), axis=1)
    out = maps[None, :, :] ^ bits[:, None, None]
    assert out.size == 322560 * 16
    return 1 << out.reshape(-1, 16).T


def image(group, x):
    return np.sum(group[points(x)], axis=0)


def reps(group, sel):
    seen = np.zeros(n, dtype=bool)
    for x in sel[::-1]:
        if seen[x]:
            continue
        y = image(group, x)
        seen[y] = True
        stabilizer = y == x
        assert np.count_nonzero(stabilizer) > 0
        count, rem = divmod(len(y), np.count_nonzero(stabilizer))
        assert not rem
        yield x, count, stabilizer
    assert seen.sum() == len(sel)


def all_pairs():
    group = linear()
    for u, b, keep in reps(group, codes):
        subgroup = group[:, keep].copy(order="C")
        for k, r, _ in reps(subgroup, codes[(codes & u) == 0]):
            yield u, k, b * r


def terms(C):
    planes = C[wt[C] == 4]
    six = C[wt[C] == 6]
    eight = C[wt[C] == 8]
    ones = 65535
    hyp = {np.sum(powers[wt[bits & a] % 2 == 1]) for a in range(1, 16)}
    hyp.update({ones - i for i in hyp})
    assert (len(planes), len(six), len(eight), len(hyp)) == (140, 448, 870, 30)
    terms = []

    def add(s, b, t, weight):
        # t flips the transform on odd intersection with u.
        # It represents a fourth power or a switch from 1 to 3.
        assert not s & b and not t & b
        z = F(weight * int(scale))
        assert z.denominator == 1
        terms.append((s, b, t, z.numerator, int(wt[s] + wt[b])))

    a = F(2, 5)
    d = F(193, 200)
    add(0, 0, 0, 6144 - 480 * a - 3840 * d)
    for x in powers:
        add(0, x, 0, F(867, 10) + F(240, 32))
        for y in powers[powers < x]:
            add(0, x | y, 0, a)
    for s in planes:
        add(s, 0, 0, F(4149, 50))
        for x in powers:
            if x & s:
                add(0, x, s ^ x, F(-240, 32 * 35))
            else:
                add(s, x, 0, (a + d) / 2)
    for s in six:
        add(s, 0, 0, 12 + F(3760, 28672))
        for i in points(s):
            add(s, 0, 1 << i, F(-3760, 28672 * 6))
    for s in eight:
        add(s, 0, 0, d)
    for h in hyp:
        for i in points(h):
            add(0, h ^ (1 << i), 0, F(-336, 30720))
    z = np.array(terms, dtype=I)
    print("summands", len(z))
    assert np.sum(z[:, 3] << z[:, 4]) == 128 * 6144 * scale
    assert np.sum(np.abs(z[:, 3]) << z[:, 4]) < 2**38
    return z.T


def sign(a, b):
    # All array entries before the final test have magnitude below 2^39.
    assert 1414213**2 < 2 * 10**12 < 1414214**2
    assert np.max(np.abs(a)) < 2**39 and np.max(np.abs(b)) < 2**39
    q = 1000000 * a + 1414213 * b
    r = q + b
    assert np.array_equal(np.sign(q), np.sign(r))
    return np.sign(q)


def main():
    C = words()
    assert len(C) == 2048
    s, b, t, q, total = terms(C)
    m, j = np.unique(s, return_inverse=True)
    j = j.reshape(-1)
    # Choose the complementary eleven bits, distinct from those of test.cc.
    fixed = sum(1 << i for i in [7, 11, 13, 14, 15])
    assert len(np.unique(C & ~fixed)) == 2048
    ch = codes[codes & fixed == 0]
    D = (1 - 2 * (wt[ch[:, None] & m] % 2)).copy(order="C")
    cases = pairs = errors = nerror = zeros = neg = 0
    for u, k, count in all_pairs():
        cases += 1
        pairs += count
        use = ((s & k) | (b & u)) == 0
        z = wt[s & u]
        phase = 1 - 2 * ((wt[k & b] + wt[u & t]) % 2)
        term = (use * q * phase) << (total - (z + 1) // 2)
        v = np.zeros((2, len(m)), dtype=I)
        np.add.at(v, (z % 2, j), term)
        p = D @ v[0]
        if not u:
            assert not v[1].any()
            assert np.all((p == 0) | (p >= 4 * scale))
            if not k:
                assert p[0] == 128 * 6144 * scale
            if (p == 0).any():
                assert k in C
                zeros += np.count_nonzero(p == 0)
                # The two laws used in the odd-parity penalty agree at every zero.
                six = m[wt[m] == 6]
                ind = np.searchsorted(m, six[(six & k) == 0])
                sphere = D[p == 0][:, ind].sum(axis=1)
                if k:
                    assert not sphere.any()
                else:
                    comp = sphere * (1 - 2 * (wt[ch[p == 0]] % 2))
                    assert np.array_equal(comp, sphere)
            continue
        r = D @ v[1]
        if wt[u] >= 5:
            assert np.all(sign(p - 5 * scale // 4, r) >= 0)
        else:
            assert np.all(sign(p + 147 * scale, r) >= 0)
            bad = sign(p, r) < 0
            assert np.all((sign(p - 13 * scale // 25, r) >= 0) | bad)
            if bad.any():
                errors += 1
                nerror += count
                neg += count * np.count_nonzero(bad)
    assert (cases, pairs, errors, zeros, neg) == (996, 3**16, 18, 6471, 5717248)
    print("orbit representatives", cases, "pairs", pairs, "rows checked", 2048 * cases)
    print("exceptional orbits", errors, "pairs", nerror, "negative rows", neg)
    print("zero rows for empty U", zeros, "odd penalty verified")
    print("PASS")


if __name__ == "__main__":
    assert __debug__
    main()
