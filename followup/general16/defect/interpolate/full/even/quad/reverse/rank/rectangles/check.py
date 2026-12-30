"""Independent of the LP solvers. Verify all numeric bounds using integer and rational operations."""

import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from profiles import tests, pieces, half_pieces, check_one
from incidence import verify
import mid


def verify_tree(piece, node):
    assert type(node) is list
    if type(node[0]) is int:
        check_one(piece, node)
        return 1
    return sum(
        verify_tree(child, subtree) for child, subtree in zip(half_pieces(piece), node, strict=True)
    )


if __name__ == "__main__":
    assert __debug__
    mid.run()
    cert = json.loads(Path("cert.json").read_text())
    total = 0
    for t, trees in zip(tests(), cert, strict=True):
        total += sum(
            verify_tree(piece, node) for piece, node in zip(pieces(*t), trees, strict=True)
        )
    print("angular tests", len(cert), "subintervals", total)
    verify(json.loads(Path("prices.json").read_text()))
    print("all checks passed")
