"""Reproduce the two comparator columns from their published formulas."""

import argparse
from hashlib import sha256
import json
from math import comb
from pathlib import Path
import re

from flint import arb, ctx, fmpq_poly as Poly

SOURCE = "https://hdl.handle.net/1721.1/125646"
ARCHIVE_HASH = "373e3885c601bb29bd8e8d61abe1cc72427199e79c2edeaff035d129301c7db3"
HEADER = re.compile(rb"Scaling dimensions for c_total=(\d+), N=(\d+):\s*")


def extract(path):
    """Select the first gap at the highest supplied order for each dimension."""
    chosen = {}
    digest = sha256()
    next_gap = None
    with path.open("rb") as stream:
        for line in stream:
            digest.update(line)
            if next_gap is not None:
                n, order = next_gap
                if n not in chosen or order > chosen[n][0]:
                    chosen[n] = order, line.strip().decode("ascii")
                next_gap = None
                continue
            if line.startswith(b"Scaling dimensions for c_total="):
                header = HEADER.fullmatch(line)
                if header:
                    n, order = map(int, header.groups())
                    if 97 <= n <= 128:
                        next_gap = (n, order)
    assert digest.hexdigest() == ARCHIVE_HASH
    return [{"dimension": n, "order": order, "gap": gap}
            for n, (order, gap) in sorted(chosen.items())]


def numerical_density(n, gap):
    import mpmath as mp

    with mp.workdps(75):
        return mp.nstr((mp.pi * mp.mpf(gap) / 2) ** (mp.mpf(n) / 2)
                       / mp.gamma(mp.mpf(n) / 2 + 1), 35)


def cohn_zhao(n):
    """Enclose the smallest bound from Cohn–Zhao's Appendix A, Proposition 2.1."""
    ctx.prec = 176
    t = Poly([0, 1])
    previous, current = Poly([1]), t
    largest = arb(0)
    candidates = []
    k = 1
    # The largest Gegenbauer root increases strictly with degree.
    while largest <= arb(1) / 2:
        following = ((2 * k + n - 2) * t * current - k * previous) / (k + n - 2)
        roots = following.numer().complex_roots()
        assert sum(count for _, count in roots) == k + 1
        # All roots are real since this is an orthogonal polynomial.
        assert all(z.imag.contains(0) for z, _ in roots)
        ordered = sorted((z.real for z, _ in roots), key=lambda x: x.mid())
        right = ordered[-1]
        assert all(x < right for x in ordered[:-1]) and right < 1
        factor = 4 * comb(k + n - 2, k)
        value = ((1 - largest) / 2) ** (arb(n) / 2) * factor / (1 - right)
        candidates.append((k, value))
        previous, current = current, following
        largest = right
        k += 1
    assert largest > arb(1) / 2
    best, incumbent = min(candidates, key=lambda row: row[1].mid())
    assert all(incumbent < x for j, x in candidates if j != best)
    return best, incumbent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    args = parser.parse_args()
    rows = extract(args.archive)
    assert [row["dimension"] for row in rows] == list(range(97, 129))
    for row in rows:
        n = row["dimension"]
        row["density_approx"] = numerical_density(n, row["gap"])
    print(json.dumps(rows, indent=2))


if __name__ == "__main__":
    main()
