"""Check all sharp coefficients and the extra equality conditions using integers."""

import json
from itertools import product, combinations_with_replacement
from functools import lru_cache
from math import comb, prod
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertions")


@lru_cache(None)
def character(k, label, difference):
    if label == 0:
        return 1
    if label == k + 1:
        return -1 if difference == k + 1 else 1
    if difference == k + 1:
        return 0
    return sum(
        (-1) ** j * comb(difference, j) * comb(k - difference, label - j) for j in range(label + 1)
    )


def check(blocks, values):
    indices = list(product(*(range(k + 2) for k in blocks)))
    assert len(values) == len(indices) and all(type(a) == int and a >= 0 for a in values)
    assert values[0] > 0
    nonzero = [(r, y) for r, y in zip(indices, values) if y]
    zeros = [r for r, y in zip(indices, values) if not y]
    if blocks == (8, 8):
        assert (9, 0) not in zeros and (0, 9) not in zeros
    if blocks == (4, 12):
        assert (0, 13) not in zeros
        # The second index cannot be a label character in an odd first degree.
        assert all(i not in (1, 3) or j == 8 - i for i, j in zeros)
    attained = set()
    worst = 0
    for q in indices:
        changed = sum(k for k, d in zip(blocks, q) if d == k + 1)
        ordinary = sum(d for k, d in zip(blocks, q) if d <= k)
        s4 = changed + 4 * ordinary
        if 0 < s4 < 16:
            continue
        f = sum(y * prod(character(k, i, d) for k, i, d in zip(blocks, r, q)) for r, y in nonzero)
        if not s4:
            assert f == 4096 * values[0]
            continue
        assert f <= 0
        if f:
            worst = max(worst, f) if worst else f
            continue
        assert changed % 4 == 0
        if blocks == (8, 8) and changed == 8:
            assert ordinary in (2, 4, 6)
        if blocks == (4, 12) and changed == 12:
            assert ordinary in (1, 3)
        attained.add(changed)
    print(
        blocks,
        "constant",
        values[0],
        "nonzero coefficients",
        len(nonzero),
        "largest negative",
        worst,
        "possible changes",
        sorted(attained),
    )


def verify():
    rows = json.loads(Path(__file__).with_name("tables.json").read_text())
    target = {
        p for p in combinations_with_replacement(range(1, 15), 3) if sum(p) == 16 and p != (4, 4, 8)
    }
    target.update({(4, 12), (8, 8)})
    assert len(target) == 22
    for blocks, v in rows:
        k = tuple(blocks)
        target.remove(k)
        check(k, v)
    assert not target
    print("All 22 sharp functions and equality tests passed")


if __name__ == "__main__":
    verify()
