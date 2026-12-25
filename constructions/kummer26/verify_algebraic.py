"""Verify the minimum and center density of Kummer's original 26D packing."""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from functools import cache
from itertools import combinations_with_replacement

import numpy as np
import sympy as sp

from coordinates import C_POLY, D_POLY, coordinates
from verify_rational import GRID, grid_coordinates, residues


c, d = sp.symbols("c d")
F = (
    340*c**4 + 400*c**3*d**2 - 540*c**3*d - 760*c**3 + 720*c**2*d**4
    - 920*c**2*d**3 + 33*c**2*d**2 - 220*c**2*d - 100*c**2
    + 80*c*d**4 + 52*c*d**3 - 48*c*d**2 + 272*c*d + 240*c
    + 144*d**6 - 184*d**5 - 71*d**4 + 260*d**3 - 246*d**2 - 16*d - 8
)
G = (
    -320*c**2*d**2 + 2400*c**2*d + 36*c**2 - 320*c*d**3 - 448*c*d**2
    - 220*c*d - 24*c - 368*d**4 + 424*d**3 + 617*d**2 - 556*d + 4
)


@dataclass(frozen=True)
class Interval:
    low: Fraction
    high: Fraction

    @classmethod
    def of(cls, value):
        return value if isinstance(value, cls) else cls(Fraction(value), Fraction(value))

    def __add__(self, other):
        other = self.of(other)
        return Interval(self.low + other.low, self.high + other.high)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.high, -self.low)

    def __sub__(self, other):
        return self + (-self.of(other))

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        other = self.of(other)
        candidates = [x*y for x in (self.low, self.high) for y in (other.low, other.high)]
        return Interval(min(candidates), max(candidates))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.of(other)
        assert other.high < 0 or other.low > 0
        return self * Interval(1 / other.high, 1 / other.low)

    def contains(self, other):
        other = self.of(other)
        return self.low <= other.low <= other.high <= self.high


def evaluate(poly, argument):
    total = Interval.of(0)
    for coefficient in poly.all_coeffs():
        total = argument * total + Fraction(coefficient)
    return total


def check_roots():
    c_range = Interval(Fraction("0.03414602442204204650689835390818"),
                       Fraction("0.03414602442204204650689835390819"))
    d_range = Interval(Fraction("0.00578309262431468450238470443384771556126777867"),
                       Fraction("0.00578309262431468450238470443384771556126777869"))
    c_poly = sp.Poly.from_list(C_POLY, c)
    d_poly = sp.Poly.from_list(D_POLY, d)
    for poly, bounds in ((c_poly, c_range), (d_poly, d_range)):
        assert poly.count_roots(0, bounds.high) == 1
        assert poly.eval(bounds.low) * poly.eval(bounds.high) < 0
    result = sp.Poly(sp.resultant(F, G, c), d)
    assert result.rem(d_poly).is_zero
    linear = sp.Poly(sp.subresultants(F, G, c)[-2], c)
    assert linear.degree() == 1
    denominator, negative_numerator = map(lambda expr: sp.Poly(expr, d), linear.all_coeffs())
    root = -evaluate(negative_numerator, d_range) / evaluate(denominator, d_range)
    assert c_range.contains(root)
    # Substitution of the linear root, after clearing denominators, verifies
    # both equations and the published polynomial for c at the exact root d.
    numerator = -negative_numerator
    for equation in (F, G, c_poly.as_expr()):
        as_polynomial = sp.Poly(equation, c)
        cleared = sp.Poly(0, d)
        for (exponent,), coefficient in as_polynomial.terms():
            term = sp.Poly(coefficient, d) * numerator**exponent
            cleared += term * denominator**(as_polynomial.degree() - exponent)
        assert cleared.rem(d_poly).is_zero
    return c_range, d_range


def near_horizontal(difference, mod_four, sums, cutoff, grid):
    shifted = difference + grid * mod_four
    exact_offsets = (shifted + 2*grid) % (4*grid) - 2*grid
    nearest = (exact_offsets - difference) // grid
    squared_lengths = (exact_offsets**2).sum(axis=1)
    for index in np.flatnonzero(squared_lengths <= cutoff):
        budget = cutoff - int(squared_lengths[index])
        closest = [int(x) for x in nearest[index]]
        parity = (int(sums[index]) - sum(closest)) % 8 // 4
        alternatives = []
        for axis, offset in enumerate(exact_offsets[index]):
            costs = []
            for step in (-1, 1, -2, 2):
                increment = 8*step*grid*int(offset) + 16*step**2*grid**2
                assert increment >= 0
                if increment <= budget:
                    costs.append((step, increment))
            if costs:
                alternatives.append((axis, costs))
        point = closest.copy()

        def assemble(index, remaining, wrong_sum):
            if index == len(alternatives):
                if wrong_sum == 0:
                    yield tuple(point)
                return
            axis, choices = alternatives[index]
            yield from assemble(index + 1, remaining, wrong_sum)
            for step, cost in choices:
                if cost <= remaining:
                    point[axis] = closest[axis] + 4*step
                    yield from assemble(index + 1, remaining - cost, wrong_sum ^ (step % 2))
            point[axis] = closest[axis]

        yield from assemble(0, budget, parity)


def check_geometry(c_range, d_range, contact_records=None):
    h_squared, first, second, shifts = coordinates(c_range, d_range)
    height = Interval(Fraction("3.45732474716569850629193269327701"),
                      Fraction("3.45732474716569850629193269327703"))
    assert 0 < height.low and (height * height).contains(h_squared)
    assert 2*height.low > Fraction(13, 2)
    assert max(Interval.of(x[24]).high for x in shifts) - min(Interval.of(x[24]).low for x in shifts) < 3
    physical_shifts = [height * x[25] for x in shifts]
    assert max(x.high for x in physical_shifts) - min(x.low for x in physical_shifts) < 5

    grid_first, grid_second, grid_shifts = grid_coordinates(GRID)
    exact_vectors = (first, second, *shifts)
    grid_vectors = (grid_first, grid_second, *grid_shifts)
    for exact, grid in zip(exact_vectors, grid_vectors):
        for value, approximant in zip((*exact[:25], height*exact[25]), grid):
            assert Interval(Fraction(int(approximant)-1, GRID),
                            Fraction(int(approximant)+1, GRID)).contains(value)
    assert all(Interval.of(value).contains(Fraction(int(approx), GRID))
               for value, approx in zip(first, grid_first))

    # If the original length is at most sqrt(32), the last two components
    # force |b| <= 1 and |a-b| <= 2. Rounding then changes each component by
    # at most 3/GRID and the Euclidean length by at most 18/GRID.
    cutoff = 32*GRID**2 + 216*GRID + 324
    # With a step of at least three, one horizontal coordinate alone exceeds
    # this cutoff since the nearest component has magnitude at most 2*GRID.
    assert cutoff < (10*GRID)**2
    mod_four, sums = residues()
    symbolic_height, u, v, cosets = coordinates(c, d)
    height_poly = sp.Poly(symbolic_height, c, d, domain=sp.QQ)
    valid_residuals = {sp.Poly(expression, c, d, domain=sp.QQ): label for expression, label in
                       ((0, "identity"), (-F/2, "F"), (G, "G"))}
    contacts = Counter()

    @cache
    def square(expression):
        return sp.Poly(expression**2, c, d, domain=sp.QQ)

    for i, j in combinations_with_replacement(range(len(cosets)), 2):
        if i == j and i != 0:
            continue
        for b in (-1, 0, 1):
            for a in range(b-2, b+3):
                if i == j and (a, b) <= (0, 0):
                    continue
                grid_relative = grid_shifts[j] - grid_shifts[i] + a*grid_first + b*grid_second
                vertical = int(grid_relative[24])**2 + int(grid_relative[25])**2
                if vertical > cutoff:
                    continue
                relative = tuple(y-x+a*first+b*second for x, y, first, second in zip(cosets[i], cosets[j], u, v))
                vertical_square = square(sp.cancel(relative[25]*symbolic_height))
                for point in near_horizontal(grid_relative[:24], mod_four, sums, cutoff-vertical, GRID):
                    horizontal_square = sum(square(x+y) for x, y in zip(point, relative[:24]))
                    residual = (horizontal_square + square(relative[24]) - 32) * height_poly + vertical_square
                    assert residual in valid_residuals, (i, j, a, b, point, residual)
                    contacts[valid_residuals[residual]] += 1
                    if contact_records is not None:
                        contact_records.add((i, j, a, b, *point))
    assert contacts == {"identity": 304, "F": 2304, "G": 256}
    assert (Interval.of(2) / height).low > Fraction("0.5784819611289313")
    assert (Interval.of(2) / height).high < Fraction("0.5784819611289314")
    return contacts, Interval.of(2) / height


def check_parameter_family(c_range, d_range):
    c_box = Interval(Fraction("0.02"), Fraction("0.05"))
    d_box = Interval(Fraction(0), Fraction("0.02"))
    assert c_box.contains(c_range) and d_box.contains(d_range)
    c_powers = [Interval.of(1)]
    d_powers = [Interval.of(1)]
    for _ in range(6):
        c_powers.append(c_powers[-1] * c_box)
        d_powers.append(d_powers[-1] * d_box)

    def at_box(expression):
        return sum(Fraction(coefficient) * c_powers[i] * d_powers[j]
                   for (i, j), coefficient in sp.Poly(expression, c, d).terms())

    def gradient(expression):
        return at_box(sp.diff(expression, c)), at_box(sp.diff(expression, d))

    def determinant(first, second):
        return first[0]*second[1] - first[1]*second[0]

    first, second = gradient(F), gradient(-G)
    objective = gradient(40*c*c + 8*d*d)
    assert determinant(first, second).low > 0
    assert determinant(objective, second).low > 0
    assert determinant(first, objective).low > 0


if __name__ == "__main__":
    root_ranges = check_roots()
    counts, _ = check_geometry(*root_ranges)
    check_parameter_family(*root_ranges)
    print(f"Exact contact types: {dict(counts)}")
    print("0.5784819611289313 < 2/h < 0.5784819611289314")
    print("Unique density maximizer at minimum squared distance 32 on the verified parameter box")
