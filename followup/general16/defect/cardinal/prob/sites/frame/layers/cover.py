"""Integer-only proof of the joint covering estimate. No inputs."""

from collections import Counter
from fractions import Fraction


code = [sum(((i & j).bit_count() % 2) << (j - 1) for j in range(1, 16)) for i in range(16)]
shift = sum(1 << (j - 1) for j in [1, 2, 3, 4, 8, 12])
assert len(set(code)) == 16
assert Counter((x ^ shift).bit_count() for x in code) == {6: 10, 10: 6}
assert Counter(x.bit_count() for x in code) == {0: 1, 8: 15}
assert all((a & b).bit_count() % 2 == 0 for a in code for b in code + [shift])
D = 420


def bound(labels):
    out = []
    c = [0] * 15
    a = count = 0
    for b in sorted(labels, key=int.bit_count):
        m = b.bit_count()
        assert 0 <= m <= 15
        if m > 7:
            break
        count += 1
        a += m if m else 4
        for j in range(15):
            c[j] += D // 2
            if m == 0:
                c[j] -= 4 * D // 15
            elif (b >> j) & 1:
                assert D % m == 0
                c[j] += 4 * D // m - 2 * D
        out.append((m, count, 2 * D * a + sum(max(0, z) for z in c)))
    # Average all mismatch sets of size at most m, then take the best m.
    return min(
        Fraction(v, 4 * D * k)
        for j, (m, k, v) in enumerate(out)
        if j == len(out) - 1 or out[j + 1][0] > m
    )


def main():
    H = {}
    for i in range(2**15):
        if i not in H:
            labels = [i ^ a for a in code]
            h = bound(labels)
            assert all(b not in H for b in labels)
            for b in labels:
                H[b] = h
    assert len(H) == 2**15
    pairs = Counter()
    for b, a in H.items():
        x, y = sorted((a, H[b ^ shift]))
        assert (x <= Fraction(25, 8) and y <= Fraction(25, 8)) or (
            x <= Fraction(23, 8) and y <= Fraction(7, 2)
        )
        pairs[x, y] += 1
    print("Squared covering bounds for the adjacent layers")
    for p, n in sorted(pairs.items()):
        print(*p, n)
    print("PASS", sum(pairs.values()), "labels,", len(H) // 16, "cosets")


if __name__ == "__main__":
    main()
