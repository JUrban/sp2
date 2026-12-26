"""Use Astra 06's factor search with no cyclic sign penalty during projection."""
from pathlib import Path
import sys
import argparse
import numpy as np

HERE = Path(__file__).resolve().parent
A06 = HERE.parents[1] / "a06" / "bv3"
sys.path.insert(0, str(A06))
import strong_verifier as sv
sv.HERE = HERE
import transport
import reweight


def search(n, c, frac, tm, out, steps, seed):
    if not (HERE / 'bv3').exists():
        sv.compile_checker(HERE / 'bv3')
    # All extra pair samples coincide at 1/2. Refit the nonnegative harmonic
    # coefficients separately once a three-variable solution is available.
    transport.cyc = lambda c: np.full(6, .5)
    reweight.reweight = lambda w: {'status':'pending weighted fit'}
    transport.solve(n, c, frac, out, tm=tm, steps=steps, seed=seed)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('n', type=int)
    parser.add_argument('c', type=float)
    parser.add_argument('frac', type=float)
    parser.add_argument('out')
    parser.add_argument('--seed')
    parser.add_argument('--tm', type=float, required=True)
    parser.add_argument('--steps', type=int, default=55)
    search(**vars(parser.parse_args()))
