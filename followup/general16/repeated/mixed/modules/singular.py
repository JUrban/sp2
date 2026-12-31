"""Independent small finite-module examples.  No optimizer required.

We enumerate cliques of the graph of allowed distances outside a specified
maximal singular subgroup.  An order-nine subgroup can be cyclic or ternary.
The ternary type with nonzero secondary product is represented by 3*(Z/9)^2
in a hyperbolic plane over Z/9.  To test generation of the full quotient in
the last model we also require two independent normals.
"""

from itertools import product


def scan(m, form, universe, row, spans=lambda points: True):
    v = [x for x in universe if not form(x) % m and not row(x)]
    N = len(v)
    matrix = [[form(tuple(a - b for a, b in zip(x, y))) % m for y in v] for x in v]

    def run(sign):
        neigh = [
            set(j for j, d in enumerate(ds) if i != j and (sign * d) % m <= m // 2)
            for i, ds in enumerate(matrix)
        ]
        winner = []

        def rec(current, pool):
            nonlocal winner
            if len(current) > len(winner) and spans([v[i] for i in current]):
                winner = current
            while pool and len(current) + len(pool) > len(winner):
                i = pool.pop()
                rec(current + [i], pool & neigh[i])

        rec([], set(range(N)))
        return len(winner)

    pos, neg = run(1), run(-1)
    assert pos == neg
    return N, pos


def check():
    # A semicircle on the full cyclic module can have more than sqrt(order)
    # elements if the requirement of singularity is dropped.
    assert {((a - b) ** 2) % 9 for a, b in product(range(4), repeat=2)} == {0, 1, 4}
    for k in (3, 5, 7, 9, 15, 21, 25):
        N, size = scan(k, lambda x: x[0] * x[1], product(range(k), repeat=2), lambda x: x[1] == 0)
        print("hyperbolic plane mod", k, "available", N, "maximum", size)
        if k in (3, 5, 7):
            assert size == k - 1
        if k == 9:
            assert size <= 9
        if k == 15:
            assert size <= 19

    def spans(points):
        return any((a * d - b * c) % 3 for (a, b), (c, d) in product(points, repeat=2))

    N, size = scan(
        9,
        lambda x: x[0] * x[1],
        product(range(9), repeat=2),
        lambda x: x[0] % 3 == x[1] % 3 == 0,
        spans,
    )
    assert size <= 6
    print("ternary row, nonzero secondary form", N, size)
    N, size = scan(
        3,
        lambda x: x[0] * x[2] + x[1] * x[3],
        product(range(3), repeat=4),
        lambda x: x[2] == x[3] == 0,
    )
    assert size <= 8
    print("ternary row, zero secondary form", N, size)


if __name__ == "__main__":
    check()
