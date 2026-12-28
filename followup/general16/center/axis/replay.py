"""Verify the whole chain. Set --jobs to run different files in parallel."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from scalar import Input, frac, check
from pairs import pairs
from triangles import Triangles


def verify(path):
    m = Input(path)
    m.rays()
    m.singles()
    check(m.gap > 0)
    pairs(m)
    for i in [0, 1]:
        Triangles(m, i).run()
    return str(m.lo), str(m.hi), str(m.ratio)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    root = Path(__file__).parent / "chain"
    paths = sorted(root.glob("*.json"))
    with ProcessPoolExecutor(max_workers=args.jobs) as executor:
        results = list(executor.map(verify, paths))
    end = frac("0.003364")
    for path, (lo, hi, ratio) in zip(paths, results):
        print(path.name, lo, hi, float(frac(ratio)), flush=True)
        check(frac(lo) == end and frac(hi) > end)
        end = frac(hi)
    check(end == frac("0.01256"))
    print("All checks passed through", end)
