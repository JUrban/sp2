"""Check the displayed table in Section 5 without computing any square roots."""

from fractions import Fraction


sq2 = Fraction(275807, 195025)
assert 1 < sq2 and sq2**2 < 2


def inverse(k):
    # Upper bound on 2^(-k/2)
    return 1 / (Fraction(2) ** (k // 2) * sq2 ** (k % 2))


table = [
    # k, D0, lower numerator for s (millionths), A, B
    (9, 256, 1000000, 411, 288),
    (10, 192, 866025, 262, 219),
    (11, 160, 790569, 194, 166),
    (12, 144, 750000, 164, 138),
    (13, 136, 728868, 150, 132),
    (14, 132, 718070, 145, 132),
    (15, 130, 712609, 143, 128),
    (16, 129, 709863, 143, 128),
]
assert [row[0] for row in table] == list(range(9, 17))
for k, D0, num, A, B in table:
    assert D0 == 128 + 2 ** (16 - k)
    s = Fraction(num, 1000000)
    assert 0 < (16 * s) ** 2 <= D0
    assert 1000 * s * (s - Fraction(1, 2) - 2 * inverse(k)) > A > B
    for j in range(1 + k // 2):
        b = k - 2 * j
        u = min(Fraction(1, 4), inverse(b))
        if j == 0:
            checks = [500 * (b + 4) * inverse(b)]
        else:
            c = Fraction(1, 2**j)
            # ordinary estimate times 1000
            checks = [250 * c * (1 + c) * (1 - u) + 500 * u]
            if b >= 8:
                checks.append(500 * (c * (b + 4) * inverse(b) + (1 - c) * u))
        assert any(q < B for q in checks)
    print("verified row", k, "with", 1 + k // 2, "binary ranks")
