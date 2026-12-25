"""Check constant-weight subcodes that certify the 27D planar-site upper bound."""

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


if __name__ == "__main__":
    for stock in stocks():
        verify_three_coordinate_projections(stock)
    # The low-radius estimate is at most one at t=23/25, and the two-colour
    # estimate holds on [23/25, 1] by concavity and its endpoint estimates.
    assert 64 * 23**25 < 9 * 25**25
    assert 9**2 * 25**25 > 23**27
