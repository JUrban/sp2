"""Check the finite horizontal-character cases in the supercell rigidity proof."""

import json
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from pathlib import Path

import numpy as np
import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form

from coordinates import coordinates, residue_masks
from verify_algebraic import Interval, check_geometry, check_roots
from verify_jamming import COORDINATE_GRID, GRADIENT_GRID, check_base_cell, near_integer, verified_inverse_bound


def excludes_zero(value):
    value = Interval.of(value)
    return value.high < 0 or value.low > 0


def labels_mod_four():
    labels = {0: 0}
    for mask in [2**24-1, *residue_masks()]:
        if mask not in labels:
            bit = len(labels)
            labels.update({x ^ mask: y ^ bit for x, y in labels.items()})
    assert len(labels) == 1024 and labels[2**24-1] == 1
    return labels


def verify_contact_groups(exact_contacts, root_ranges):
    groups = defaultdict(list)
    for i, j, a, b, *point in sorted(exact_contacts):
        groups[i, j, a, b].append(tuple(point))
    self_points = groups.pop((0, 0, 1, 0))
    expected = set()
    for axis in range(24):
        for sign in (-1, 1):
            difference = [-4] + [0]*23
            difference[axis] += sign*4
            expected.add(tuple(difference))
    assert set(self_points) == expected and all(i != j for i, j, _, _ in groups)

    _, first, second, shifts = coordinates(*root_ranges)
    directions = {}
    differences = {}
    for (i, j, a, b), points in groups.items():
        key = i, j, a, b
        directions[key] = tuple(Interval.of(y-x+a*u+b*v) for x, y, u, v in
                                zip(shifts[i][24:], shifts[j][24:], first[24:], second[24:]))
        differences[key] = {tuple(x-y for x, y in zip(point, points[0])) for point in points}

    independent = set()
    for k, l in combinations(directions, 2):
        (a, b), (x, y) = directions[k], directions[l]
        if excludes_zero(a*y-b*x):
            independent.add(frozenset((k, l)))
    final_edges = {key for key, direction in directions.items() if excludes_zero(direction[1])}
    assert len(final_edges) == len(directions)
    column_generators = sorted(set.union(*(differences[key] for key in final_edges)))
    basis = hermite_normal_form(sp.Matrix(column_generators).T)
    assert basis.shape == (24, 24) and abs(basis.det()) == 2**38
    reachable = {0}
    for _ in range(7):
        reachable |= {j for i, j, _, _ in final_edges if i in reachable} | {
            i for i, j, _, _ in final_edges if j in reachable
        }
    assert reachable == set(range(8))

    # These two directions have phases differing by the first oblique period.
    assert {(0, 4, 0, 0), (0, 4, 1, 0)} <= final_edges

    labels = labels_mod_four()

    def horizontal_class(point):
        parity = point[0] % 2
        assert all(value % 2 == parity for value in point)
        mask = sum(((value-parity)//2 % 2) << i for i, value in enumerate(point))
        return labels[mask], parity

    classes = {key: {horizontal_class(point) for point in lifts} for key, lifts in differences.items()}
    incident = [tuple(key for key in directions if i in key[:2]) for i in range(8)]
    checked = 0
    for linear in range(len(labels)):
        for sign in (0, 1):
            if linear == sign == 0:
                continue
            # The odd generator squares to the all-ones word, whose label is 1.
            odd_phase = (linear & 1)+2*sign
            split_groups = {
                key for key, quotient in classes.items()
                if any((2*((linear & word).bit_count() % 2) + odd*odd_phase) % 4
                       for word, odd in quotient)
            }
            for keys in incident:
                split_incident = [key for key in keys if key in split_groups]
                assert any(frozenset(pair) in independent for pair in combinations(split_incident, 2))
            checked += 1
    assert checked == 2047
    print(f"Certified two independent vanishing conditions at every site for {checked} finite characters")


def verify_last_period_only(exact_contacts, root_ranges):
    anchors = json.loads(Path(__file__).with_name("supercell_rank_data.json").read_text())
    records = sorted(exact_contacts)
    _, first, second, shifts = coordinates(*root_ranges)

    def direction(index, coefficient):
        assert 0 <= index < len(records)
        i, j, a, b, *point = records[index]
        assert b == coefficient and i != j
        relative = tuple(y-x+a*u+b*v+w for x, y, u, v, w in
                         zip(shifts[i], shifts[j], first, second, (*point, 0, 0)))
        # A common diagonal rescaling of the final displacement coordinate
        # converts these raw directions to the required contact covectors.
        values = np.array([round(Fraction(near_integer(x)*GRADIENT_GRID, COORDINATE_GRID))
                           for x in relative], dtype=np.int64)
        assert Fraction(1, COORDINATE_GRID) < Fraction(1, 2*GRADIENT_GRID)
        return i, j, values

    rigid = []
    for index in anchors["b_zero"]:
        i, j, values = direction(index, 0)
        row = np.zeros((8, 26), dtype=np.int64)
        row[i], row[j] = -values, values
        rigid.append(row[1:].ravel())
    assert len(rigid) == 182
    assert verified_inverse_bound(np.array(rigid)) < 30

    spanning = [direction(index, -1)[2] for index in anchors["b_negative_one"]]
    assert len(spanning) == 26
    assert verified_inverse_bound(np.array(spanning)) < 5
    print("Certified ranks 182 and 26 for the contacts involving only the final period character")


if __name__ == "__main__":
    roots = check_roots()
    contacts = set()
    check_geometry(*roots, contact_records=contacts)
    check_base_cell(roots, contacts)
    verify_contact_groups(contacts, roots)
    verify_last_period_only(contacts, roots)
