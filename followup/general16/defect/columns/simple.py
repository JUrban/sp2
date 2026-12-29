"""Arithmetic of the binary rank trade and isolated length-one sums."""

from fractions import Fraction as F


def zonal(t, k=6):
    out = [F(1), t]
    for j in range(1, k):
        out.append(((2 * j + 14) * t * out[j] - j * out[j - 1]) / (j + 14))
    return out


def paired():
    # The sign matrix W is a Walsh matrix, E detects equal labels.
    for R in [1, 2, 4, 8, 16]:
        for a, b in [(4, True), (2, True), (2, False), (1, False), (0, True), (0, False)]:
            W = (-1) ** a
            x = zonal(F(a, 4))
            v = (
                F(2584, 341) * x[6]
                + (R * b + W) * (F(38760, 341) * x[6] + F(45, 22) * x[2])
                + (R * b - W) * (F(2925, 682) * x[2] + F(2040, 31) * x[4])
            )
            target = F(240) + (R - 1) * F(5760, 31)
            assert v + 1 == (target if a == 4 else 0)
        print("Walsh order", R**2, "paired points at most", int(2 * target))


def length_one():
    b = [1, F(765, 11), 680, F(15504, 11)]
    c = [F(1, 4), -F(45, 44), -F(85, 4), F(969, 44)]

    def f(t):
        return F(3, 4) * t * t * (t * t - 1) * (t * t - 4)

    for i in range(-4, 5):
        h = zonal(F(i, 4))[::2]
        assert f(F(i)) == sum(x * y for x, y in zip(h, b, strict=True))
        assert f(F(i, 2)) == sum(x * y for x, y in zip(h, c, strict=True))
        assert f(F(i, 2)) <= F(135, 256) * (i % 2)
    L = sum(c[i] ** 2 / b[i] for i in range(1, 4))
    assert L <= F(128, 125)
    print("Cauchy comparison", L)
    for n in (3900, 4170):
        for u in (600, 1000, 1300, 1550):
            print(
                "At",
                n,
                "with at most",
                u,
                "unpaired, D_e/U above",
                int((F(n, 4) - F(135, 256) * u) ** 2 / (u * L)),
            )


if __name__ == "__main__":
    assert __debug__
    paired()
    length_one()
