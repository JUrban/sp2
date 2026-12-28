"""Exact examples of spectral cancellation and the common-time identity."""

from fractions import Fraction as F
from itertools import product
from math import gcd
from functools import reduce

if not __debug__:
    raise RuntimeError("Enable assertions")


def add(*xs):
    return tuple(sum(col) for col in zip(*xs)) if xs else (0,) * 4


def root(n):
    j = n % 8
    return tuple((1 if j < 4 else -1) * int(j % 4 == i) for i in range(4))


def times(x, y):
    return tuple(
        sum(a * b * root(i + j)[k] for i, a in enumerate(x) for j, b in enumerate(y))
        for k in range(4)
    )


def multiply(x, scalar):
    return tuple(scalar * a for a in x)


# The motif is any subset of the eight positions j/4 modulo period two.
# Its frequencies are k/2, with coefficients in Q[z]/(z^4+1).
# The coefficient common to all grids has denominator two.
masks = {}
for residues in range(8):
    blocked = [0, 1, 4]
    mask = [(residues >> blocked.index(k * k % 8)) & 1 for k in range(8)]
    masks[residues] = tuple(
        multiply(add(*(root(k * j) for k in range(8) if mask[k])), F(1, 8)) for j in range(8)
    )
    for k in range(8):
        assert add(*(times(b, root(-k * j)) for j, b in enumerate(masks[residues]))) == multiply(
            root(0), mask[k]
        )

nonzero = zero = cancellations = cases = 0
for indicator in product([0, 1], repeat=8):
    points = [j for j in range(8) if indicator[j]]
    freqs = [k for k in range(8) if any(add(*(root(-k * j) for j in points)))]
    for residues, weights in masks.items():
        fourier = any((residues >> [0, 1, 4].index(k * k % 8)) & 1 for k in freqs)
        physical = any(any(add(*(weights[(j - u) % 8] for u in points))) for j in range(8))
        assert fourier == physical
        nonzero += fourier
        zero += not fourier
        cancellations += bool(points and residues and not fourier)

    # Shortest period, from the motif and independently from the spectrum.
    if points:
        shift = next(j for j in range(1, 9) if all(indicator[(p + j) % 8] for p in points))
        assert F(shift, 4) == F(2, reduce(gcd, freqs, 8))

    # Modulated Gaussian mean at time Q=8. At x=j/4 on the grid
    # t=u/4 + 2Z the variable part has phase n^2/4 - (j-u)n/16.
    # Average over n and its translate by 8 first to keep only eighth roots.
    for j in range(8):
        total = add()
        for u in points:
            a = j - u
            if a % 2:
                continue
            average = multiply(add(*(root(2 * n**2 - a * n // 2) for n in range(8))), F(1, 8))
            if a:
                assert not any(average)
                continue
            # At x=t the constant phase is 1. Multiply by the grid density
            # 1/2 and the common-time constant sqrt(8)*exp(-pi*i/4).
            total = add(total, times(average, add(root(0), root(-2))))
        assert total == multiply(root(0), indicator[j])
        cases += 1

print("Nonzero masked measures", nonzero)
print("Zero masked measures", zero)
print("Cancellations with nonempty motif and nontrivial mask", cancellations)
print("Exact indicator evaluations", cases)
