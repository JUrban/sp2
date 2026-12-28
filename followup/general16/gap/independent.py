"""Alternative arithmetic check by cyclic gaps and a common modulus."""

from math import gcd

if not __debug__:
    raise RuntimeError("Enable assertions")


def longest_gap(p, a):
    positions = sorted({a * j * j % p for j in range(1, p)})
    return max(y - x for x, y in zip(positions, positions[1:] + [p + positions[0]]))


for p in range(11, 41):
    if any(p % k == 0 for k in range(2, p)):
        continue
    L = max(longest_gap(p, a) for a in range(1, p))
    assert 13 * L <= 5 * p
    print("Largest cyclic gap at prime", p, "is", L, "steps")

# A prime >= 41 is handled by the degree-two minorant.
# Higher powers of odd primes add a coset of the group of order p.
# Powers 32 and above add a coset of order four.
N = 16 * 3 * 5 * 7
edges = []
for r in range(N // 2 + 1, N):
    margin = max(min(x - N // 2, N - x) for j in range(N) if gcd(j, N) == 1 for x in [r * j**2 % N])
    if 24 * margin < N:
        d = gcd(N, r)
        print("Exceptional residue", r // d, "/", N // d, "margin", margin, "/", N)
    assert 60 * margin >= N
    if 60 * margin == N:
        edges.append(r)
print("Attaining equality", edges)
