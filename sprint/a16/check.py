"""Finite exact checks for the two-stock theorem. Run with ordinary Python 3."""
from fractions import Fraction
from math import comb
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
    for k in (17, 18):
        bounds.append(max(55*2**22 // 7936, 63*2**22 // (7936 + 2**(27-k))))
    assert bounds[17:] == [29491, 31278]
    bounds.extend([32206]*10)
    assert len(bounds) == 29
    for k in range(29):
        for h in range(29-k):
            assert bounds[k] + bounds[h] <= 32768
            assert (bounds[k] + bounds[h] == 32768) == (k == h == 14)
            if (k, h) != (14, 14):
                assert bounds[k] + bounds[h] <= 32718
    print("All pairs checked. Equality requires two affine 14-spaces.")

    for d in range(1, 8):
        copies = 2 if d <= 4 else 1
        volume = sum(comb(28, i) for i in range((d-1)//2 + 1))
        assert 32768 * copies * d**14 < 32718 * 2**28 * volume
    assert (2**14) * sum(comb(28, i) for i in range(5)) > 2**28
    a, b = stocks()
    for words in a, b:
        assert len(set(words)) == len(words) == 2**14
        assert min(w.bit_count() for w in words if w) == 8
    verify_matching_construction(a, b, punctures=0, normal_dimension=0)


if __name__ == "__main__":
    main()
