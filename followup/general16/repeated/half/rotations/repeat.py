"""Independent enumeration over every padded multiset of group prices.

This computes all seven maxima under the avoidance inequalities of twelve.tex,
including the padded last prices. Integer counts use a large fixed scale.
"""

from itertools import combinations_with_replacement
from fractions import Fraction


S = (1 << 40) * 3**9


def envelope(g, outer):
    base = S * 256 * 5**g * 3 ** (12 - 2 * g) // (8**g * 4 ** (12 - 2 * g))
    p, q = (3, 5) if outer else (2, 3)
    count = 7 if outer else 9
    start = 6 - g if outer else 0
    bounds = [base * p ** max(0, k - start) // q ** max(0, k - start) for k in range(1, count + 1)]
    # For inner j>8 or outer j>6 the true avoidance bound is zero.
    # Upward rounding or even omitting these rows is also valid.
    for k in range(count - 1):
        assert (base * p ** max(0, k + 1 - start)) % q ** max(0, k + 1 - start) == 0
    bounds[-1] = 0
    vals = {}
    for twice in combinations_with_replacement((1, 2, 4, 8, 16, 32), count):
        debit = S // (4 * twice[0])
        top = base
        seen = 0
        for p2, b in zip(twice, bounds):
            debit += S // (2 * p2)
            seen += S * p2 // 2
            top = min(top, max(seen + b, S * p2 if outer else 0))
        vals[top] = max(vals.get(top, 0), debit)
    past = -1
    for limit in sorted(vals, reverse=True):
        if vals[limit] > past:
            past = vals[limit]
            yield limit, past


if __name__ == "__main__":
    for g in range(7):
        a, b = [list(envelope(g, i)) for i in [False, True]]
        peak = max(min(x, y) + r + s for x, r in a for y, s in b)
        print(g, "envelope lengths", len(a), len(b), "upper mass", Fraction(peak, S))
        assert 1024 * peak <= 16169 * S
    assert 1024 * peak == 16169 * S
