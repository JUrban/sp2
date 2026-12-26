"""Fit the relative nonorigin amplitude on fixed shell certificates."""
from decimal import Decimal
from fractions import Fraction
import json
import math
import sys
import time

import numpy as np

from mixture import radial_lp
from radial import floats, HERE, ref, codes, radial_check
from replay import DIMS, kernel


def refine(n):
    path = HERE / f'certificates/d{n}.json'
    old = ref.read(path)
    X, Y, c = [np.array(list(map(float, seq))) for seq in kernel(old)]
    B = sum(c)
    linear = float(Fraction(old['between'][0]))
    diagonal = sum(floats(old['long'])) / B
    a = float(Fraction(old['amplitude']))
    amplitudes = a + np.array([-.004, -.002, -.001, -.0005, -.0002, -.0001,
                               0, .0001, .0002, .0005, .001, .002, .004])
    models = [(X, Y, linear, diagonal, old['split'], t, B) for t in amplitudes]
    degree = len(old['laguerre']) - 1
    s = float(Fraction(old['s0']))
    counts = codes(n, False, old.get('extra', []))
    z = radial_lp(n, s, degree, old['margin'], models, counts)
    H0 = sum((-1)**i * p for i, p in enumerate(z[:degree + 1]))
    est = sum(z) * (s / 8)**(n / 2) / math.gamma(1 + n / 2) / H0
    gain = (1 - est / float(old['upper'])) * 1e6
    costs = z[degree + 1:degree + 1 + len(models)]
    # Pair allowances are concave in the amplitude, so their weighted average
    # never exceeds the allowance at the weighted mean amplitude.
    best = amplitudes @ costs / costs.sum()
    print(f'{n}D {a:.8f} -> {best:.8f}, estimated decrease {gain:.5f} ppm', flush=True)
    if gain < .015:
        return
    w = dict(old, amplitude=str(Fraction(best)), C=str(Fraction(costs.sum())),
             laguerre=[str(Fraction(p)) for p in z[:degree + 1]],
             costs=[str(Fraction(p)) for p in z[degree + 1 + len(models):]])
    upper = radial_check(w)
    # The angular blocks and profile are unchanged and will be rechecked in replay.py.
    if upper < Decimal(old['upper']) and old == ref.read(path):
        path.write_text(json.dumps(w, indent=2) + '\n')
        print(f'{n}D saved {upper}', flush=True)


if __name__ == '__main__':
    for dim in list(map(int, sys.argv[1:])) or DIMS:
        try:
            refine(dim)
        except (ValueError, AssertionError) as error:
            print(dim, repr(error), flush=True)
