"""Check constant-weight subcodes that certify the 27D planar-site upper bound."""

from fractions import Fraction
from itertools import combinations, product


WIDTH = 14
SEED = 471


def stocks():
    mask = (1 << WIDTH) - 1
    columns = [((SEED << i) | (SEED >> (WIDTH-i))) & mask for i in range(WIDTH)]
    transposed = [sum(((column >> i) & 1) << j for j, column in enumerate(columns))
                  for i in range(WIDTH)]
    yield span((1 << i) | (column << WIDTH) for i, column in enumerate(columns))
    yield span(column | (1 << (i+WIDTH)) for i, column in enumerate(transposed))


def span(generators):
    words = [0]
    for generator in generators:
        words.extend([word ^ generator for word in words])
    return words


def constant_weight_subspaces(words):
    spaces = set()
    ordered = sorted(words)
    for i, first in enumerate(ordered):
        for j in range(i+1, len(ordered)):
            second = ordered[j]
            pair = first ^ second
            if pair not in words:
                continue
            for third in ordered[j+1:]:
                if third != pair and all(third ^ x in words for x in (first, second, pair)):
                    spaces.add(tuple(sorted(span((first, second, third)))))
    return spaces


def verify_three_coordinate_projections(stock):
    assert len(set(stock)) == len(stock) == 2**WIDTH
    assert min(word.bit_count() for word in stock if word) == 8
    words = {word for word in stock if word.bit_count() == 8}
    assert len(words) == 546
    spaces = constant_weight_subspaces(words)
    covered = set()
    patterns = set(combinations(range(2*WIDTH), 3))
    for space in spaces:
        _, a, b, *_ = space
        c = next(word for word in space if word not in (0, a, b, a ^ b))
        assert set(space) == set(span((a, b, c))) <= words | {0}
        classes = [[] for _ in range(8)]
        for i in range(2*WIDTH):
            label = (((a >> i) & 1) << 2) | (((b >> i) & 1) << 1) | ((c >> i) & 1)
            classes[label].append(i)
        for x, y, z in combinations(range(1, 8), 3):
            if x ^ y ^ z:
                covered.update(tuple(sorted(coords)) for coords in product(classes[x], classes[y], classes[z]))
    assert covered == patterns
    print(f"Found {len(spaces)} constant-weight subspaces covering all {len(covered)} triples")


def verify_matching_construction(first, second, punctures=3, normal_dimension=2):
    # The stock generators form orthogonal bases over the binary field.
    assert all((first[1 << i] & second[1 << j]).bit_count() % 2 == 0
               for i, j in product(range(WIDTH), repeat=2))

    def parity(bank, coordinates):
        return (bank + sum((x+bank)//2 for x in coordinates)) % 2

    for coordinates in product(range(4), repeat=normal_dimension):
        for axis in range(normal_dimension):
            shifts = [tuple(x+delta if i == axis else x for i, x in enumerate(coordinates))
                      for delta in (2, 4)]
            for bank in (0, 1):
                assert parity(bank, shifts[0]) != parity(bank, coordinates)
                assert parity(bank, shifts[1]) == parity(bank, coordinates)
        for neighbor in product(*[(x-1, x) for x in coordinates]):
            inner = sum(x*y for x, y in zip(coordinates, neighbor))
            assert (parity(0, coordinates)+parity(1, neighbor)) % 2 == (1+inner) % 2

    dimension = 2*WIDTH - punctures + normal_dimension
    sites = 2 * 4**normal_dimension * 2**(WIDTH-punctures)
    period_volume = 2*4**(2*WIDTH-punctures) * 8**normal_dimension
    assert Fraction(sites**2 * 8**dimension, period_volume**2) == Fraction(2)**(normal_dimension-punctures)
    print(f"Dimension {dimension}, {punctures} punctures, {normal_dimension} normal axes, {sites} sites per cell")


if __name__ == "__main__":
    first, second = stocks()
    for stock in (first, second):
        verify_three_coordinate_projections(stock)
    # The low-radius estimate is at most one at t=23/25, and the two-colour
    # estimate holds on [23/25, 1] by concavity and its endpoint estimates.
    assert 64 * 23**25 < 9 * 25**25
    assert 9**2 * 25**25 > 23**27
    verify_matching_construction(first, second)
