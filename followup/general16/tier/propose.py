"""Produce comparison.json from local and radial proposals. Run both proof checks separately."""

from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import json
import sys


def decimal(x, k, upper=False):
    a = int(x * 10**k) + int(upper)
    return f"{a // 10**k}.{a % 10**k:0{k}d}"


def proposals(folder):
    raw = (folder / "claim.json").read_bytes()
    base = json.loads(raw)
    assert Q(base["sigma"]) == 16

    added = 2 * sum(
        v * n for v, n in zip(base["short_counts"], [7031, 7161, 7670, 7220, 7244], strict=True)
    )

    def quotient(name):
        z = json.loads((folder / name).read_text())
        s = sum(z[::2]) - sum(z[1::2])
        assert s > 0
        return Q(256, 40320) * (sum(z) + Q(base["G"][0][0][0] + added, 131070)) / s

    q = quotient("z.json")
    f = quotient("finite.json")
    v = Q("3.141592653589793") ** 8 / (40320 * f)
    return [sha256(raw).hexdigest(), decimal(q, 15, True), decimal(f, 15, True), decimal(v, 13)]


if __name__ == "__main__":
    print(json.dumps(proposals(Path(sys.argv[1])), indent=2))
