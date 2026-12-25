"""Read the numerical archive and replay the Cohn–Zhao comparator."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "beyond"))
from comparators import ARCHIVE_HASH, HEADER, SOURCE, cohn_zhao, numerical_density


def extract(path, lower, upper):
    """Select the first recorded gap at the highest supplied order."""
    digest = sha256()
    chosen = {}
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
                    if lower <= n <= upper:
                        next_gap = n, order
    assert digest.hexdigest() == ARCHIVE_HASH
    return [
        dict(dimension=n, order=order, gap=gap, density_approx=numerical_density(n, gap))
        for n, (order, gap) in sorted(chosen.items())
    ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--lower", type=int, default=129)
    parser.add_argument("--upper", type=int, default=256)
    args = parser.parse_args()
    if args.lower < 129 or args.upper < args.lower:
        parser.error("Choose an increasing dimension range starting at 129 or later")
    print(json.dumps(extract(args.archive, args.lower, args.upper), indent=2))


if __name__ == "__main__":
    main()
