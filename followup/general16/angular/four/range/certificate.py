"""Replay the moment obstructions with standard Python and integer arithmetic."""

import sys
from pathlib import Path

here = Path(__file__).resolve().parent
sys.path[:0] = [str(here), str(here.parent)]
from framecheck import frames, small
from law import Law
from squares import verify
from upper import verify as compare


def check(path):
    w = Law(path)
    small(w)
    frames(w)
    for n in (2, 3, 4):
        verify(w, n)
    print("verified", w.N, w.d1, w.d, flush=True)
    return w.N, w.d1, w.d


if __name__ == "__main__":
    if len(sys.argv) > 1:
        for path in sys.argv[1:]:
            check(path)
    else:
        for n, d1, d in [(8626, 8, 8), (8363, 10, 10), (8350, 10, 10), (8000, 12, 12)]:
            assert check(here / f"int{n}.json") == (n, d1, d)
        for deg, k in [(8, 8626), (10, 8364), (12, 8326), (14, 8313), (16, 8313)]:
            assert int(compare(deg)) == k
