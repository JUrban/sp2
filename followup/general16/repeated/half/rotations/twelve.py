"""Seven steps for twelve binary character bits. All arithmetic is rational."""

from fractions import Fraction as Q


def maximum(g):
    return 256 * Q(5, 8) ** g * Q(3, 4) ** (12 - 2 * g)


def cost(n, j, x):
    if not j:
        return Q(n, 2) + Q(1, 4)
    if j == 1:
        return Q(2 * n + 1, 8 * x)
    return Q(j - 1, 2) + Q(1, 4) + Q(n + 1 - j, 4 * x)


def chain():
    target = Q(16169, 1024)
    inner = cost(9, 0, 0)
    outer = cost(7, 0, 0)
    a = target - inner - outer
    # Inner price number and lower bound, then outer lower bound at 7-g.
    steps = ((4, 2, 0), (2, 2, 0), (2, 2, 1), (1, 2, 2), (1, 4, 4), (1, 4, 8), (1, 8, 8))
    for j, x, y in steps:
        gs = [g for g in range(7) if maximum(g) > a]
        assert gs and maximum(6) * Q(2, 3) ** j + j * Q(x, 2) <= a
        inner = cost(9, j, x)
        if y:
            for g in gs:
                k = 7 - g
                assert max(Q(3, 5) * maximum(g) + k * Q(y, 2), y) <= a
            outer = max(cost(7, 7 - g, y) for g in gs)
        next_a = target - inner - outer
        print(
            "A >",
            a,
            "g >=",
            min(gs),
            "inner",
            j,
            x,
            "outer",
            y,
            "debits",
            inner,
            outer,
            "new A >",
            next_a,
        )
        assert next_a > a
        a = next_a
    assert a == maximum(6)


if __name__ == "__main__":
    print("capacity from g=0 to 6", *(maximum(g) for g in range(7)))
    chain()
