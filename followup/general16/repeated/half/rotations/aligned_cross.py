"""Independent avoidance check with variable-length lists and explicit bit words."""

from fractions import Fraction as Q
from functools import cache
from itertools import product


@cache
def word_mass(h, j, u):
    total = 0
    for word in product([0, 1], repeat=h):
        if j > h or any(word[:j]):
            continue
        total += Q(1, 2 ** max(sum(word), u))
    return total * 2 ** (8 - h)


def largest(m, h, fractional):
    scale = Q(3, 4) ** (m - fractional) * Q(1, 2) ** fractional
    need = Q(3199 - 7 * fractional, 200) - Q(m, 2)
    factor = Q(1, 2) if h == m and not fractional else 1
    answer = -1
    for u in [0, 1]:
        C = [scale * word_mass(h, j, u) for j in range(h + 2)]

        def visit(j, total, debit, upper, last):
            nonlocal answer
            bound = debit + (h + u - j) * Q(factor, 4 * last)
            if bound <= answer or upper + bound < need:
                return
            if upper + debit >= need:
                answer = max(answer, debit)
            if j == h + u:
                return
            x = last
            while x <= 16:
                visit(
                    j + 1, total + x, debit + factor / (4 * x), min(upper, C[j + 1] + total + x), x
                )
                x *= 2

        # An empty list needs no bonus.
        # For nonempty lists compute it as a function of the actual first price.
        if not u and C[0] >= need:
            answer = max(answer, Q(0))
        for p in (Q(1, 2), 1, 2, 4, 8, 16):
            p = Q(p)
            visit(1, p, Q(2 + u, 8) * factor / p, min(C[0], C[1] + p), p)
    return "-" if answer < 0 else answer


def costs():
    for m, R in zip(range(3, 6), [Q(9, 8), Q(1, 2), Q(5, 32)]):
        Z = Q(m, 2)
        A = Q("15.995") - Z - R
        assert A > Q(40, 3)
        assert Q(1549, 256) + Q(48, 7) < A
        assert Q(1549, 256) + 8 + 2 * R / 3 + 17 * Z / 24 + Q(29, 96) / (A - 8) < Q("15.995")
        assert A - Q(8, 3) * (R + 5 * Z / 4 + Q(".015")) > Q(256, 2 ** (2 * m))


if __name__ == "__main__":
    costs()
    for f in [1, 0]:
        for m in range(3, 6):
            print(f, m, *(largest(m, h, f) for h in range(m, 9)))
