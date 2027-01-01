"""Reconstruct the projected-neighbor bounds from the previous certificates."""

import sys
import os
from pathlib import Path

assert __debug__
root = Path(__file__).resolve().parent
sys.path.insert(0, str(root))
from proof import M

p = root.parents[2] / "defect/interpolate/full/even/quad/reverse/rank/sums"
sys.path.insert(0, str(p))
os.chdir(p)
import audit

jobs, classes = audit.catalog()
caps = audit.angles(jobs)
upper = [max(caps.get(b, b) for i, _, _, _, b in classes if i == d) for d in range(16)]
print("Upper b by affine dimension", upper)
assert all(x <= y for x, y in zip(upper, M, strict=True))
print("PASS projected-neighbor inputs")
