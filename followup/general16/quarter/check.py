"""Finite Fourier certificate for quarter-period sites in dimension 16."""

from math import comb

# Each list is indexed by a, the number of odd coordinates.
# The list index b is the number of coordinates equal to 2 mod 4.
TABLE = (
    (524288, 138930, 98270, 26787, 16384, 4358, 1806, 495, 0, -1, -42, -26, 0, -11, 4, -3),
    (32768, 6186, 3630, 551, 0, -1, -74, 0, 0, 0, 5),
    (0, -966, -186, -141, 0, -3, 14, 0, 0, 0, -1),
    (0, -62, -3, -4, 0, -2, -2),
)


def weight(a, b):
    if b >= len(TABLE) or a >= len(TABLE[b]):
        return 0
    return TABLE[b][a]


def pairs():
    return ((a, b) for b in range(17) for a in range(17 - b))


def transform(c, d):
    # Coefficients of (1-y)^c (1-2x+y)^d (1+2x+y)^(16-c-d).
    H = {(0, 0): 1}
    for l, t in [(0, -1)] * c + [(-2, 1)] * d + [(2, 1)] * (16 - c - d):
        K = H.copy()
        for (i, j), v in H.items():
            K[i + 1, j] = K.get((i + 1, j), 0) + l * v
            K[i, j + 1] = K.get((i, j + 1), 0) + t * v
        H = K
    return sum(weight(*p) * v for p, v in H.items())


def expected_zero(c, d):
    return d in {0: (4, 6, 8, 10, 12, 16), 4: (3, 5, 7, 9), 8: (2, 4, 6), 12: (1, 3), 16: (0,)}.get(
        c, ()
    )


def check():
    assert weight(0, 0) == 2**19
    assert sum(comb(16, a) * comb(16 - a, b) * 2**a * weight(a, b) for a, b in pairs()) == 2**31
    for a, b in pairs():
        s = a + 4 * b
        if s < 8:
            continue
        p = 4 * int(s == 14 and b < 3) - 37 * int(s == 10)
        assert weight(a, b) <= 2**b * p
    ft = {p: transform(*p) for p in pairs()}
    assert ft[0, 0] == 2**31 and len(ft) == 153
    for (c, d), v in ft.items():
        assert (v == 0) == expected_zero(c, d)
        if v:
            assert v >= 2576
        else:
            assert (c + 4 * d) % 8 == 0 and c + 4 * d >= 16
    assert min(v for v in ft.values() if v > 0) == 2576
    print("Physical and Fourier orbits", len(ft))
    print("Identity values", weight(0, 0), ft[0, 0])
    print("Fourier zeros", sorted(p for p, v in ft.items() if not v))
    print("Minimum positive value", min(v for v in ft.values() if v > 0))
    print("All checks passed")


if __name__ == "__main__":
    assert __debug__
    check()
