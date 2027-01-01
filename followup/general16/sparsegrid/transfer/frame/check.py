"""Small rational inequalities for signs, frames and the three-outlier result."""

from fractions import Fraction as F


def verify(condition):
    if not condition:
        raise ArithmeticError("failed comparison")


def exclusions():
    base = []
    connected = []
    for m in range(1, 30):
        for k in range(1, m + 1):
            l = m - k
            gain = F(4 * k * (96 - 2 * l) ** 2, 320 + 64 * k - k * l) - 16 * k
            base.append((gain, k, l))
            if l >= 2 and l <= 34 - m:
                connected.append((gain - min(l * l // 4, 16), k, l))
    verify(min(base) == (F(176, 89), 1, 28))
    verify(min(connected) == (F(288, 23), 1, 16))
    print("Cauchy gains", len(base), min(base), len(connected), min(connected))


def degrees():
    # N six-sets with pairwise intersection <=2, b opposite roots.
    counts = 0
    for b in range(17):
        for n in range(1, 17):
            if (16 - b) * (4 + 2 * n) < 36 * n:
                continue
            charge = F(48 + b, 32) * n
            union = (18 * n + n + 1) // (n + 2)
            if b == 0 and n >= 11:
                verify(6 * n > 16 * 4)
                verify(charge == F(3 * n, 2))
            elif (b, n) == (1, 10):
                verify(charge <= 1 + 14 * 2)
            else:
                verify(union >= charge)
            counts += 1
    print("Nonempty integer channels", counts)


def signs():
    # Fifteen columns plus a constant. For a full code the sums on
    # five columns have total 0 and squared sum 80.
    def hist(size, width):
        if width == 1:
            yield (size,)
            return
        for a in range(size + 1):
            for tail in hist(size - a, width - 1):
                yield (a, *tail)

    choices = []
    for t in hist(16, 6):
        if t[0] + t[1] > 1:
            continue
        if sum((2 * i - 5) * a for i, a in enumerate(t)):
            continue
        if sum((2 * i - 5) ** 2 * a for i, a in enumerate(t)) != 80:
            continue
        verify(t[0] == 1 or (t[1] == 1 and t[5] == 2))
        choices.append(t)
    print("At most one forbidden word", choices)


def outliers():
    for m in range(18):
        e = 16 if m <= 14 else 30 - m
        verify(16 * m + 15 * (512 + e + 3) <= 8192)
    for m in range(18, 30):
        verify(16 * m + 15 * (512 + 3) <= 8192)
    print("Three outliers checked for all m below 30")


if __name__ == "__main__":
    exclusions()
    degrees()
    signs()
    outliers()
