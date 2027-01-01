"""Marked tests on independently oriented lines. Integer arithmetic."""

import sys
from pathlib import Path
from collections import Counter

sys.path.insert(0, str(Path(__file__).resolve().parent))
from linecheck import read
import integral


def signed(data):
    N, B, t, Q = data
    u = sorted({x for v in Q for x in v}, reverse=True)
    assert set(map(abs, u)) == set(t)
    y = {x: i for i, x in enumerate(u)}
    return N, B, u, Counter({tuple(y[x] for x in v): w for v, w in Q.items()})


if __name__ == "__main__":
    for p in sys.argv[3:]:
        data = signed(read(p))
        integral.verify(p, int(sys.argv[1]), int(sys.argv[2]), signed_data=data)
