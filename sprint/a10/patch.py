"""Verify the finite ingredients for the radius-37 local Kummer criterion."""
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
import sys
import numpy as np

KUMMER = Path(__file__).resolve().parents[2] / "constructions" / "kummer26"
sys.path.insert(0, str(KUMMER))
from coordinates import residue_masks
from verify_algebraic import check_geometry, check_roots, near_horizontal
from verify_rational import GRID, grid_coordinates, horizontal_minimum, residues


def run():
    check_geometry(*check_roots())
    g = GRID
    assert g == 10**8
    u, v, shifts = grid_coordinates(g)
    assert int(v[25])-1 > 69*g//10
    mod_four, sums = residues()
    # check_geometry bounds each physical coordinate within 1/g, u exact.
    # Error in any progression difference below is at most 5 sqrt(26)/g.
    gap = 2**62
    for i in range(8):
        for j, k in combinations_with_replacement(range(8), 2):
            if i == j == k:
                continue
            for b, delta in product(range(-1, 2), repeat=2):
                diff = shifts[j]+shifts[k]-2*shifts[i]-(b+delta)*u-b*v
                vertical = sum(int(t)**2 for t in diff[24:])
                if vertical > g*g:
                    continue
                gap = min(gap, vertical + horizontal_minimum(diff[:24], mod_four, sums, g))
    assert 5*5*26 < 26**2 < (g//100)**2 < gap
    print("Nonconstant three-term progressions excluded modulo the period lattice")

    code = residue_masks()
    words = [w for w in code if w.bit_count() == 12]
    assert len(words) == 592
    assert sum(w.bit_count() == 8 for w in code) == 215
    for size, limit in ((2, 120), (4, 16)):
        counts = []
        for axes in combinations(range(24), size):
            mask = sum(1 << i for i in axes)
            counts.append(sum((mask & word) == mask for word in words))
        assert min(counts) == limit
        print(f"Every {size}-subset is covered by at least {limit} weight-twelve supports")

    # Count distinct horizontal periods of each allowed residue reaching
    # a slightly smaller ball. All integer-grid errors in norm are <26/g.
    radius = 17*g//2
    assert 24*(2*g)**2 + 16*g*g < 2**63
    cutoff = (radius-26)**2
    counts = []
    for i, j in combinations(range(8), 2):
        count = 0
        for a, b in product(range(-1, 2), repeat=2):
            diff = shifts[j]-shifts[i]+a*u+b*v
            remaining = cutoff - sum(int(t)**2 for t in diff[24:])
            if remaining < 0:
                continue
            # One nearest representative per residue with the sum correction.
            x = diff[:24]
            y = (x + g*mod_four + 2*g) % (4*g) - 2*g
            parity = ((y-x)//g).sum(axis=1) % 8 != sums
            cost = (y*y).sum(axis=1) + parity*(16*g*g - 8*g*np.max(np.abs(y), axis=1))
            count += int(np.count_nonzero(cost <= remaining))
        counts.append(count)
    assert min(counts) >= 6000
    print(f"At least {min(counts)} sites from every other residue in a model ball of radius 8.5")

    diff = u + v
    remaining = cutoff - sum(int(t)**2 for t in diff[24:])
    points = set(near_horizontal(diff[:24], mod_four, sums, remaining, g))
    assert len(points) >= 1024
    print(f"{len(points)} distinct periods with oblique coefficients (1,1) of length below 8.5")


if __name__ == "__main__":
    run()

