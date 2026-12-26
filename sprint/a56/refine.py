"""Refine interpolated pilot roots by a bounded dual Newton iteration."""
import argparse
import json

from search import HERE, pilot, interpolate, evaluate, solve, upwards
from nodes import polish


def refine(n, d, first, second, precision, steps, clip, write):
    p1, p2 = (pilot(m, d) for m in (first, second))
    points, s = interpolate(n, p1, p2, None)
    for i in range(steps):
        points = polish(n, points, s, precision, clip)
    witness = solve(n, points, s, precision)
    density, leaves = evaluate(witness)
    print(f'{n}D PASS  density < {upwards(density)}  leaves={leaves}')
    if write:
        data = dict(dimension=n, s0=s, points=points.tolist())
        path = HERE/f'pilot-{n}-{d}.json'
        path.write_text(json.dumps(data, indent=2)+'\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('dimension', type=int)
    parser.add_argument('degree', type=int)
    parser.add_argument('first', type=int)
    parser.add_argument('second', type=int)
    parser.add_argument('--precision', type=int, default=320)
    parser.add_argument('--steps', type=int, default=4)
    parser.add_argument('--clip', type=float, default=3.)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    refine(args.dimension, args.degree, args.first, args.second,
           args.precision, args.steps, args.clip, args.write)
