"""Finite exact checks for the two-stock theorem. Run with ordinary Python 3."""
from fractions import Fraction
from math import comb
from itertools import product
from pathlib import Path
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "constructions/vardy27"))
from verify_full_banks import COEFFICIENTS, polynomial, stocks, verify_matching_construction


def kraw(t, j):
    return sum((-1)**s * comb(j, s) * comb(28-j, t-s) for s in range(t+1))


def majorant(j):
    return Fraction(1134 + 247*kraw(2, j) + 60*kraw(4, j) + 9*kraw(6, j)
                    - 6*kraw(24, j) - 49*kraw(26, j), 1152)


def short_column_check():
    # Dimension 22 with odd dual and fewer than four weight-12 vectors.
    for small in ((), (1,), (1, 2), (1, 2, 3), (1, 2, 4)):
        for signs in product([-1, 1], repeat=11):
            it = iter(signs)
            a = [7]+[(1 if i in small else 3)*(1 if i in (1, 2, 4, 8) else next(it))
                     for i in range(1, 16)]
            for step in (1, 2, 4, 8):
                for i in range(16):
                    if not i & step:
                        a[i], a[i+step] = a[i]+a[i+step], a[i]-a[i+step]
            if all(x >= 0 and x % 4 == 0 for x in a):
                counts = sorted(x//4 for x in a)
                assert counts[-1] == 13 or (counts[-1] == 12 and counts[-5] >= 2)

    for size, pairs in [(12, 4), (13, 0)]:
        for i in range(size+1):
            j = size-i
            base = 1+comb(i, 2)+comb(j, 2)
            clique = base+max(comb(x-1, 3)+(x-1)*comb(y, 2)+pairs*min(x, y)
                              for x, y in ((i, j), (j, i)) if x)
            assert clique >= 132
    assert 2**22//132 <= 32171


def clique_bound(k):
    def H(j):
        return 7*kraw(2, j)+kraw(4, j)
    assert [H(i) for i in [0, 4, 8, 12]] == [23121, 5393, 401, -47]
    assert min(H(i) for i in range(1, 28, 2)) == -67
    assert COEFFICIENTS[12] == Fraction(1, 3675)
    assert COEFFICIENTS[4] == Fraction(2, 21)
    assert polynomial(0)//(1+COEFFICIENTS[4]) <= 32171
    best = 55*2**22//7936  # non-doubly-even case
    for odd in (0, 1):
        n = 2**(27-k-odd)
        for m in range(n):
            if k == 22 and odd and m < 4:
                # The exceptional configurations use short_column_check().
                continue
            v = 23121+401*(n-1)-448*m-67*odd*n
            d = 7*(1+odd)*n
            size = max(1, 1+(v+d-1)//d)
            best = max(best, min(2**k//size, polynomial(0)//(1+m*COEFFICIENTS[12])))
    return best


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are active")
    assert all(c > 0 for c in COEFFICIENTS.values())
    assert all(polynomial(i) <= 0 for i in range(8, 29, 2))
    assert 32206 <= polynomial(0) == Fraction(5636096, 175) < 32207
    for j in range(29):
        assert majorant(j) >= (j % 4 == 0) + 3968 * (j in (0, 28))
        assert majorant(j) == majorant(28-j)
    print("Majorant through weight 14:", *map(majorant, range(15)))

    counts = []
    for m in range(3, 18, 2):
        positive = sum(comb(m, i) for i in range(0, (m+1)//2, 2))
        negative = sum(comb(m, i) for i in range((m+1)//2, m+1) if i % 2 == 0)
        assert positive + negative == 2**(m-1)
        counts.append(min(positive, negative)*2**(17-m))
    print("Dimension 16 upper bounds:", *counts)
    assert max(counts) == 26333

    bounds = [2**min(14, k) for k in range(16)] + [max(counts)]
    short_column_check()
    bounds.extend(clique_bound(k) for k in range(17, 23))
    print("Dimension 17–22 bounds", bounds[17:])
    assert bounds[17:] == [29152, 30654, 31461, 31885, 32110, 32171]
    bounds.extend([32206]*6)
    assert len(bounds) == 29
    for k in range(29):
        for h in range(29-k):
            assert bounds[k] + bounds[h] <= 32768
            assert (bounds[k] + bounds[h] == 32768) == (k == h == 14)
            if (k, h) != (14, 14):
                assert bounds[k] + bounds[h] <= 32238
    print("All pairs checked. Equality requires two affine 14-spaces.")

    for d in range(1, 8):
        copies = 2 if d <= 4 else 1
        volume = sum(comb(28, i) for i in range((d-1)//2 + 1))
        assert 32768 * copies * d**14 < 32238 * 2**28 * volume
    assert (2**14) * sum(comb(28, i) for i in range(5)) > 2**28
    a, b = stocks()
    for words in a, b:
        assert len(set(words)) == len(words) == 2**14
        assert min(w.bit_count() for w in words if w) == 8
    verify_matching_construction(a, b, punctures=0, normal_dimension=0)


if __name__ == "__main__":
    main()
