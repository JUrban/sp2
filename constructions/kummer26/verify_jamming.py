"""Certify strict local optimality for Kummer's eight-translate period cell."""

import json
from fractions import Fraction
from functools import cache
from itertools import combinations
from pathlib import Path

import numpy as np

from coordinates import coordinates
from verify_algebraic import Interval, check_geometry, check_roots


COORDINATE_GRID = 10**16
GRADIENT_GRID = 10**10
WEIGHT_GRID = 10**16
INVERSE_GRID = 10**6


def near_integer(value):
    value = Interval.of(value)
    approximation = round(COORDINATE_GRID * (value.low + value.high) / 2)
    assert Interval(Fraction(approximation-1, COORDINATE_GRID),
                    Fraction(approximation+1, COORDINATE_GRID)).contains(value)
    return approximation


def planar_contacts():
    vectors = []
    for i, j in combinations(range(24), 2):
        for sign in (-1, 1):
            vector = [0]*24
            vector[i], vector[j] = 4, sign*4
            vectors.append(tuple(vector))
    return [(0, 0, 0, 0, *vector) for vector in sorted(vectors)]


def contact_gradients(records, c_range, d_range):
    height_squared, first, second, shifts = coordinates(c_range, d_range)
    coordinate_count = 26
    displacement_count = 9
    gauge_index = 7*coordinate_count + 25
    rows, columns = np.triu_indices(24)
    multiplicity = 1 + (rows != columns)
    raw_gradients = np.zeros((len(records), displacement_count*coordinate_count + len(rows)),
                             dtype=np.int64)

    @cache
    def relative(i, j, a, b):
        vector = tuple(y-x+a*u+b*v for x, y, u, v in zip(shifts[i], shifts[j], first, second))
        # A physical final-coordinate displacement is h times its raw value.
        # The metric coefficient cancels the denominator on h-normalized shifts.
        return tuple(near_integer(x) for x in (*vector[:25], height_squared*vector[25]))

    for index, (i, j, a, b, *point) in enumerate(records):
        base = relative(i, j, a, b)
        vector = tuple(x + y*COORDINATE_GRID for x, y in zip(base[:24], point)) + base[24:]
        for position, coefficient in ((i-1, -1), (j-1, 1), (7, a), (8, b)):
            if position < 0 or coefficient == 0:
                continue
            start = coordinate_count*position
            raw_gradients[index, start:start+coordinate_count] += [
                round(Fraction(2*coefficient*x*GRADIENT_GRID, COORDINATE_GRID)) for x in vector
            ]
        # Self-translate differences have zero motif derivative despite two
        # contributions to the same block. When i differs from j, the block
        # coefficients move at most three units of period.
        assert abs(a) <= 3 and abs(b) <= 1
        assert max(abs(x) for x in vector[:24]) <= 6*COORDINATE_GRID
        planar = np.array(vector[:24], dtype=object)
        products = multiplicity * planar[rows] * planar[columns] * GRADIENT_GRID
        denominator = COORDINATE_GRID**2
        rounded = (2*products + denominator) // (2*denominator)
        raw_gradients[index, displacement_count*coordinate_count:] = rounded.astype(np.int64)

    # Each first derivative is within 1/GRADIENT_GRID of the corresponding
    # grid entry. For the quadratic horizontal terms this follows from a
    # 1/COORDINATE_GRID coordinate error, the magnitude bound of six, and
    # a final nearest-integer rounding. The displacement terms have at most
    # six times the coordinate error before their final rounding.
    assert Fraction(24, COORDINATE_GRID) + Fraction(2, COORDINATE_GRID**2) < Fraction(1, 2*GRADIENT_GRID)
    objective = np.zeros(raw_gradients.shape[1], dtype=np.int64)
    objective[7*26 + 24] = GRADIENT_GRID//4
    objective[8*26 + 25] = GRADIENT_GRID//2
    objective[displacement_count*coordinate_count:] = (rows == columns)*(GRADIENT_GRID//2)
    return np.delete(raw_gradients, gauge_index, axis=1), np.delete(objective, gauge_index)


def verified_inverse_bound(matrix):
    dimension = len(matrix)
    assert matrix.shape == (dimension, dimension)
    # Floating point only supplies a candidate approximate inverse.
    # All bounds on the exact inverse below use integer arithmetic.
    approximate = np.linalg.inv(matrix / GRADIENT_GRID)
    preconditioner = np.rint(approximate * INVERSE_GRID).astype(np.int64)
    max_row_sum = max(sum(abs(int(value)) for value in row) for row in preconditioner)
    assert max_row_sum*int(np.max(np.abs(matrix))) + INVERSE_GRID*GRADIENT_GRID < 2**63
    inverse_residual = (np.eye(dimension, dtype=np.int64)*INVERSE_GRID*GRADIENT_GRID
                        - preconditioner @ matrix)
    norm_residual = max(sum(abs(int(value)) for value in row) for row in inverse_residual)
    true_inverse_residual = Fraction(norm_residual + max_row_sum*dimension,
                                     INVERSE_GRID*GRADIENT_GRID)
    assert true_inverse_residual < 1
    return Fraction(max_row_sum, INVERSE_GRID)/(1-true_inverse_residual)


def verify_positive_stress(gradients, objective, anchors, weights):
    dimension = gradients.shape[1]
    assert len(set(anchors)) == len(anchors) == dimension
    assert all(0 <= i < len(gradients) for i in anchors)
    assert len(weights) == len(gradients) and min(weights) > 0
    anchor_matrix = np.ascontiguousarray(gradients[anchors, :].T)
    inverse_bound = verified_inverse_bound(anchor_matrix)

    difference = objective.astype(object)*WEIGHT_GRID - gradients.T.astype(object) @ weights
    force_residual = Fraction(max(map(abs, difference)) + sum(weights), GRADIENT_GRID*WEIGHT_GRID)
    correction_bound = inverse_bound * force_residual
    assert correction_bound < Fraction(min(weights[i] for i in anchors), WEIGHT_GRID)
    return inverse_bound, correction_bound


def check_base_cell(root_ranges, exact_contacts):
    data = json.loads(Path(__file__).with_name("stress_data.json").read_text())
    records = [tuple(row) for row in data["lifts"]]
    assert len(records) == len(exact_contacts) and set(records) == exact_contacts
    gradients, objective = contact_gradients(records + planar_contacts(), *root_ranges)
    inverse_bound, correction_bound = verify_positive_stress(
        gradients, objective, data["anchors"], data["weights"],
    )
    print(f"Certified a positive stress over {len(gradients)} contacts spanning {len(objective)} dimensions")
    assert inverse_bound < 15
    assert correction_bound < Fraction(1, 10**8)
    print("The inverse norm is below 15 and the stress correction is below 10^-8")


def main():
    root_ranges = check_roots()
    exact_contacts = set()
    check_geometry(*root_ranges, contact_records=exact_contacts)
    check_base_cell(root_ranges, exact_contacts)


if __name__ == "__main__":
    main()
