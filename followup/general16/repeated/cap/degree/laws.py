"""Conditional test on exact moment tables from angular/four."""

import sys
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "angular" / "four"))
from conditional import test
from integral import read, verify
from paired import check

if not __debug__:
    raise SystemExit("Assertions required.")


def audit(name, n, pairs, level):
    N, B, t, Q = read(name)
    assert n == N
    assert [F(4 * v, B) for v in t] == [2, 1, F(11, 20), 0, -1, -2, -3]
    verify(name)
    if pairs:
        check(name, 16, total=16)
    for k in (2, 3):
        if k <= level:
            a, b = test(name, k, 2)
            assert not a and not b
            print("Passed conditional cells and axes", k)
    E = sum(w for (i, *z), w in Q.items() if i == 2)
    E3 = sum(w for (i, j, *z), w in Q.items() if i == 2 and j == 6)
    H = F((n - 2) * E3, E)
    assert H > 7
    print(
        name, "conditional cap size", H, "over 7 by at least", (1000 * H) // 1 - 7000, "thousandths"
    )


audit("band4380.json", 4380, False, 3)
audit("band4330.json", 4330, True, 3)
