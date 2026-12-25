"""Check every finite residue type for a rationalized 26D packing."""

from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction
from math import isqrt, prod

import numpy as np

from coordinates import HORIZONTAL_ROWS, coordinates, residue_masks


GRID = 10**8


def residues():
    masks = residue_masks()
    code = np.array([[(mask >> i) & 1 for i in range(24)] for mask in masks])
    assert Counter(code.sum(axis=1)) == {0: 1, 8: 215, 12: 592, 16: 215, 24: 1}
    columns = tuple(zip(*HORIZONTAL_ROWS))
    for column in columns:
        parity = column[0] % 2
        assert all(value % 2 == parity for value in column)
        assert sum(column) % 8 == 4 * parity
        assert sum(((value - parity) // 2 % 2) << i
                   for i, value in enumerate(column)) in masks
    # Eliminate entries above the diagonal by integer column operations.
    triangular = [list(row) for row in HORIZONTAL_ROWS]
    for j in range(1, 24):
        for i in range(j):
            quotient, remainder = divmod(triangular[i][j], triangular[i][i])
            if remainder:
                continue
            for row in triangular:
                row[j] -= quotient * row[i]
    # The only nonzero entries above the diagonal occur in two diagonal blocks.
    assert all(triangular[i][j] == 0 for i in range(24) for j in range(i+2, 24))
    upper_entries = [i for i in range(23) if triangular[i][i+1]]
    assert all(second > first + 1 for first, second in zip(upper_entries, upper_entries[1:]))
    assert all(triangular[i+1][i] == 0 for i in upper_entries)
    assert prod(triangular[i][i] for i in range(24)) == 2**38
    # Matching index proves completeness of these residues and sum conditions.
    assert 4**24 // len(code) == 2**38
    return np.concatenate((2*code, 2*code+1)), np.repeat([0, 4], len(code))


def horizontal_minimum(grid_difference, mod_four, sums, grid):
    shifted = grid_difference + grid * mod_four
    nearest = (shifted + 2*grid) % (4*grid) - 2*grid
    nearest_lattice_sum = ((nearest - grid_difference) // grid).sum(axis=1)
    wrong_parity = nearest_lattice_sum % 8 != sums
    adjustment = 16*grid**2 - 8*grid * np.abs(nearest).max(axis=1)
    squared_norm = (nearest**2).sum(axis=1) + wrong_parity * adjustment
    return int(squared_norm.min())


def grid_coordinates(grid):
    c = Fraction("0.0341460244220420")
    d = Fraction("0.00578309262431468")
    h = Fraction("3.4573247471656985063")
    _, first, second, shifts = coordinates(c, d)

    def rounded(vector):
        return np.array([round(grid * value) for value in vector[:25]]
                        + [round(grid * h * vector[25])], dtype=np.int64)

    return rounded(first), rounded(second), tuple(map(rounded, shifts))


def check(first, second, shifts, grid):
    assert first[24] == 4 * grid and first[25] == 0 and second[25] > 0
    assert second[24] == -4 * grid
    assert grid <= 10**8  # Intermediate squared norms fit signed 64-bit integers.
    mod_four, sums = residues()
    shortest = 32 * grid**2
    cutoff = isqrt(shortest)
    checked = 0
    witness = None
    for i, source in enumerate(shifts):
        for j in range(i, len(shifts)):
            difference = shifts[j] - source
            b_start = -((cutoff + int(difference[25])) // int(second[25]))
            b_stop = (cutoff - int(difference[25])) // int(second[25]) + 1
            for b in range(b_start, b_stop):
                a_start = b - (cutoff + int(difference[24])) // int(first[24])
                a_stop = b + (cutoff - int(difference[24])) // int(first[24]) + 1
                for a in range(a_start, a_stop):
                    if i == j and a == b == 0:
                        continue
                    relative = difference + a * first + b * second
                    vertical = int(relative[24])**2 + int(relative[25])**2
                    if vertical > shortest:
                        continue
                    horizontal = horizontal_minimum(relative[:24], mod_four, sums, grid)
                    checked += 1
                    if vertical + horizontal < shortest:
                        shortest = vertical + horizontal
                        witness = i, j, a, b
    return shortest, checked, witness


def main():
    first, second, shifts = grid_coordinates(GRID)
    separation, checked, witness = check(first, second, shifts, GRID)
    unit_radius_squared = Fraction(separation, 4*GRID**2)
    covolume = Fraction(2**40 * int(second[25]), GRID)
    center_density_squared = len(shifts)**2 * unit_radius_squared**26 / covolume**2
    assert center_density_squared > Fraction(1, 3)
    print(f"Checked {checked} nontrivial vertical lifts")
    print(f"Minimum squared distance = {separation}/{GRID**2}")
    print(f"Minimizing shift indices and vertical coefficients = {witness}")
    print(f"Covolume = {covolume}")
    with localcontext() as context:
        context.prec = 25
        center = (Decimal(center_density_squared.numerator)
                  / Decimal(center_density_squared.denominator)).sqrt()
        print(f"Center density = {center}")


if __name__ == "__main__":
    main()
