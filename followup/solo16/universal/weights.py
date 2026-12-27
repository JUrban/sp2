"""Rational endpoint comparisons for the weighted common-neighbor bound."""

from fractions import Fraction as Q


def parameters():
    for i in [33, 40, 50, 60, 75, 100, 125, 150]:
        b = Q(i, 100)
        offset = (Q(1, 15) + b * b) / (1 + b) ** 2
        slope = ((1 - 2 * b) / 15 + b * b) / (1 + b) ** 2
        cost = 1 + (i >= 100)
        loss = Q(9, 8) * ((b + Q(9, 50)) / (1 + b)) ** 2
        yield b, offset, slope, cost, loss


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    previous = None
    for b, a, c, h, l in parameters():
        assert 0 < c < 1
        assert a - Q(9, 10) * c < Q(1, 10) - Q(6, 10000)
        end = Q(6, 5)
        if previous is not None:
            v, w, j = previous
            assert j <= h and w < c
            end = min(end, (a - v) / (c - w))
        minimum = a - c * end - Q(h, 10000)
        bound = l * l / (4 * h)
        assert minimum > bound
        print(b, "through", end, "minimum", minimum, "greater than", bound)
        previous = a, c, h
    assert Q(10, 9) + Q(1, 160) < Q(9, 8)
    assert Q(1, 6) + Q(9, 8) * Q(1, 100) / Q(9, 10) < Q(9, 50)


if __name__ == "__main__":
    main()
