"""An ordinary spherical polynomial under the diagonal in the star bound."""

from certify import Q, col, zonal, read, control, one, r, switch, positive, size
from itertools import combinations_with_replacement
import sys

assert __debug__
d = Q(273, 10000)
coefs = [Q(v, 10**6) for v in [106181, 691713, 1024821, 2034854, 2612923, 934754]]
if switch:
    d = Q(468, 1000)
    coefs = [Q(v, 10**6) for v in [1899611, 9383494, 18430716, 18483104, 40308538, 0]]
if positive:
    d = Q(138, 100000)
    coefs = [Q(v, 10**6) for v in [7829, 44839, 95555, 230487, 232838, 334970]]
z = read(sys.argv[1])
k0 = 3
matrices = []
for n in map(size, range(6)):
    a = [[Q(0)] * n for _ in range(n)]
    for i, j in combinations_with_replacement(range(n), 2):
        a[i][j] = a[j][i] = z[k0]
        k0 += 1
    matrices.append(a)
assert k0 == len(z)


def value(x, t):
    result = 0 * one
    for j, M in enumerate(matrices):
        a = col(j, (x, t))
        result += (
            (1 + 3 * j * j)
            * (1 - x * x / 16) ** j
            * sum(v * w * M[i][k] for i, v in enumerate(a) for k, w in enumerate(a))
        )
    return result


def cover(A):
    if min(A) > 0:
        return 1
    assert min(A[0], A[-1]) > 0
    a, b = [], []
    while A:
        a.append(A[0])
        b.append(A[-1])
        A = [(x + y) / 2 for x, y in zip(A, A[1:])]
    return cover(a) + cover(b[::-1])


extra = [(-4 * one, 0), (-2 - r, 1)] if switch else [(r - 4, 1)]
for x, t in [(-2 * one, 0), (2 * one, 0), *extra, (r - 1, 2), (r, 3)]:
    poly = value(x, t) - d
    for a, p in zip(coefs, zonal(x / 4, 6, 16)[1:], strict=True):
        poly -= a * (p + Q(1, 4319))
    print(x, "positive leaves", cover(list(control(poly).flat)))

pair = sum(z[:3])
gamma = Q(125, 3) * 4320 * (Q(4319, 4318) * d + Q(4318, 4319) * pair)
if switch:
    gamma *= Q(2, 35)
target = 4800 if switch else 5120
if positive:
    gamma *= 168
    target = 2380
assert gamma > target
print("Coefficient at 4320", gamma, ">", target)
