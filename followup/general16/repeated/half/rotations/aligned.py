"""Inner prices in the absence of order-four characters on L.
Compute the largest debit passing all the avoidance tests, by m and h.
"""

from fractions import Fraction as Q
from itertools import combinations_with_replacement
from functools import cache

scale = 2**20
prices = [scale * 2**j // 2 for j in range(6)]
charge = {p: scale**2 // (4 * p) for p in prices}


@cache
def offers(n, u):
    return [
        (v, sum(charge[p] for p in v) + u * charge[v[0]] // 2)
        for v in combinations_with_replacement(prices, n)
    ]


def test(m, h, fractional):
    top = -1
    minimum = Q("15.96" if fractional else "15.995") - Q(m, 2)
    for u in [0, 1]:
        C = []
        for j in range(h + 1):
            bound = (
                scale
                * 2 ** (8 - h)
                * Q(3, 4) ** m
                * (Q(2, 3) if fractional else 1)
                * (Q(3, 2) ** (h - j) - Q(u, 2))
            )
            assert bound.denominator == 1
            C.append(bound.numerator)
        C.append(0)
        minimum0 = (minimum * scale).__ceil__()
        for xs, debit in offers(h + u, u):
            if not fractional and h == m:
                assert debit % 2 == 0
                debit //= 2
            if debit <= top:
                continue
            val = minimum0 - debit
            if val > C[0]:
                continue
            for j, x in enumerate(xs, 1):
                val -= x
                if val > C[j]:
                    break
            else:
                top = debit
    return None if top < 0 else Q(top, scale)


def main():
    for fractional in (True, False):
        for m in range(3, 6):
            rows = [test(m, h, fractional) for h in range(m, 9)]
            print(int(fractional), m, *("-" if x is None else x for x in rows))
            for r in rows:
                if r is not None:
                    assert (Q("15.96" if fractional else "15.995") - Q(m, 2) - r) > Q(40, 3)
            if not fractional:
                assert max(x for x in rows if x is not None) <= [Q(9, 8), Q(1, 2), Q(5, 32)][m - 3]


if __name__ == "__main__":
    main()
