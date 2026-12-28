"""Sampled relaxation only. This experiment is independent of the two verifiers."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "link"))
from test import solve

for x, h in [(3.2, 0), (3.32, 19), (3.44, 78)]:
    for limit in [0, 4320, 230]:
        print("Trial", x, h, limit, flush=True)
        solve(1.875, x, d=7, hmin=h, M=1, disk=limit)
