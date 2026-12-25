"""Restrict a radial compact cyclic certificate to a lower-dimensional plane."""

import argparse
import json
from pathlib import Path
import sys

from flint import fmpq as Q, fmpq_poly as Poly

from certify import base

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "beyond"))
from search import expand, gegenbauer


def laguerre(n, degree):
    t = Poly([0, 1])
    a = Q(n, 2)
    basis = [Poly([1]), 1 - t / a]
    for k in range(1, degree):
        basis.append(((2 * k + a - t) * basis[-1] - k * basis[-2]) / (k + a))
    return basis


def restrict(source, n):
    m = source["dimension"]
    if not 129 <= n < m:
        raise ValueError("Choose a lower dimension of at least 129")
    c = list(map(Q, source["gegenbauer"]))
    degree = len(c) - 1
    original = sum((a * b for a, b in zip(c, gegenbauer(m, degree))), Poly([]))
    retained = expand(original, gegenbauer(n, degree))
    assert retained[0] > 0 and min(retained) >= 0
    constant = retained[0]

    z = list(map(Q, source["laguerre"]))
    physical, _ = base.polynomials(m, z)
    coefficients = expand(physical, laguerre(n, len(z) - 1))
    return {
        **source,
        "dimension": n,
        "gegenbauer": [str(v / constant) for v in retained],
        "C": str(Q(source["C"]) / constant),
        "laguerre": list(map(str, coefficients)),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("dimension", type=int)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    source = json.loads(args.input.read_text())
    target = restrict(source, args.dimension)
    with args.output.open("x") as stream:
        stream.write(json.dumps(target, indent=2) + "\n")


if __name__ == "__main__":
    main()
