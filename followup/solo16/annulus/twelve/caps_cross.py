"""Independent check of shell polynomials by finite sums and Sturm sequences."""

import sys, json
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from cross import F, gegen, sturmpositive, at, add, scale, average


def run():
    data = json.loads(Path(__file__).with_name("caps.json").read_text())
    for s, target in [(6, 120000), (8, 1200000), (10, 6500000)]:
        row = data[str(s)]
        assert row[0] > 0 and min(row) >= 0
        f = add(*(scale(gegen(j), c) for j, c in enumerate(row)))
        assert at(f, 1) < average(f) * target
        assert all(at(f, F(s - j, s)) < 0 for j in [5, 4, 3, 2])
        sturmpositive(scale(f, -1), -1, F(s - 6, s))
        print("Squared length", s, "Sturm check passed")


if __name__ == "__main__":
    run()
