"""Search with the same support, zero set and coefficient scale as the paper.

Usage from this directory
    python -B find.py --verify
    python -B find.py --seconds 10
    python -B find.py --seconds 10 --bonus 37
The MILP timeout affects the numerical result. Every integer output is
checked directly. The published sign checks are standalone.
"""

import argparse

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
import sympy as sp

from check import expected_zero, pairs, weight
from cross import term


def instance(prices, bonus):
    types = [(a, b) for a, b in pairs() if a + 4 * b <= 18 and (a + 4 * b < 8 or a % 4)]
    n = len(types)
    # The first row is the value of the transform at the trivial character.
    transform = np.array([[term(c, d, *x) for x in types] for c, d in pairs()], dtype=np.int64)
    vanish = np.array([expected_zero(c, d) for c, d in pairs()], dtype=bool)
    equations = np.vstack([transform[vanish], transform[0:1], np.eye(n, dtype=int)[0]])
    targets = np.r_[np.zeros(sum(vanish), dtype=int), 4096, 1]
    reduced, pivots = sp.Matrix(np.c_[equations, targets].tolist()).rref()
    assert n not in pivots
    numerical = np.array(reduced[: len(pivots), :].tolist(), dtype=float)
    caps = []
    for a, b in types:
        s = a + 4 * b
        if s < 8:
            caps.append(np.inf)
        elif s == 14 and b < 3:
            caps.append(prices[b] * 2**b)
        elif s == 10:
            caps.append(-bonus * 2**b)
        else:
            caps.append(0)
    return types, transform, vanish, numerical, np.array(caps)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--seconds", type=float, default=5)
    parser.add_argument("--bonus", type=int, default=32)
    parser.add_argument("--prices", type=int, nargs=3, default=(4, 4, 4))
    parser.add_argument("--min-transform", type=int, default=2098)
    args = parser.parse_args()
    D = 2**19
    types, transform, vanish, eq, caps = instance(args.prices, args.bonus)
    n = len(types)
    if args.verify:
        x = np.array([weight(*t) for t in types], dtype=np.int64)
    else:
        objective = np.r_[np.zeros(n), -1]
        lower = np.r_[D, np.full(n - 1, -np.inf), args.min_transform]
        upper = np.r_[D, caps[1:], D]
        A = np.c_[eq[:, :-1], np.zeros(len(eq))]
        B = eq[:, -1] * D
        C = np.c_[transform[~vanish], -np.ones(sum(~vanish))]
        answer = milp(
            objective,
            integrality=[1] * n + [0],
            bounds=Bounds(lower, upper),
            constraints=[LinearConstraint(A, B, B), LinearConstraint(C, 0, np.inf)],
            options={"time_limit": args.seconds, "mip_rel_gap": 0.1},
        )
        print(answer.message)
        if answer.x is None:
            print("No candidate from this search")
            return
        x = np.rint(answer.x[:-1]).astype(np.int64)
    # Object dtype forces arbitrary-precision integers in this calculation.
    H = transform.astype(object) @ x.astype(object)
    if not (
        x[0] == D
        and all(x <= caps)
        and H[0] == 4096 * D
        and all(H[vanish] == 0)
        and min(H[~vanish]) >= args.min_transform
    ):
        raise ArithmeticError("Failed the exact check")
    print("Integer table in order of increasing b, then a")
    print(x.tolist())
    print("Size", n, "normalization", H[0], "minimum outside zeros", min(H[~vanish]))


if __name__ == "__main__":
    main()
