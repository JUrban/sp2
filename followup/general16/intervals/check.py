"""Independent finite tests of the time and spatial phase normalizations.

Uses exact cyclotomic arithmetic. No numerical sign checks or external solver.
Python >= 3.10.
"""

from functools import lru_cache


def even_code(labels):
    out = []
    for x in range(1 << 16):
        if x.bit_count() & 1:
            continue
        sx = 0
        for i in range(16):
            if (x >> i) & 1:
                sx ^= labels[i]
        if sx == 0:
            out.append(x)
    return out


def weight_distributions(C):
    """Cover every coset by one representative, also check reciprocal norms."""
    seen = set()
    classes = {}
    points = set(C)
    assert len(points) == 2048 and min(x.bit_count() for x in C if x) == 4
    for x in range(65536):
        if x in seen:
            continue
        coset = {x ^ y for y in C}
        assert not (coset & seen)
        seen |= coset
        A = tuple(sum(y.bit_count() == w for y in coset) for w in range(17))
        classes[(x in points, x.bit_count() % 2, A)] = True
    assert len(seen) == 65536 and len(classes) == 3
    # Walsh transform of all binary coefficients, full period 2Z^16.
    a = [int(x in points) for x in range(65536)]
    for j in range(16):
        for x in range(65536):
            if x & (1 << j):
                y = x ^ (1 << j)
                a[y], a[x] = a[y] + a[x], a[y] - a[x]
    assert {x.bit_count() for x in range(65536) if a[x]} == {0, 8, 16}
    return sorted(classes)


def divide(a, b):
    """Monic Z[t] division with remainder, in order of increasing degree."""
    a = list(a)
    assert b[-1] == 1
    d = len(a) - len(b)
    q = [0] * (d + 1)
    for k in reversed(range(d + 1)):
        q[k] = a[k + len(b) - 1]
        for j, v in enumerate(b):
            a[k + j] -= q[k] * v
    return tuple(q), a[: len(b) - 1]


@lru_cache(None)
def cyclo(n):
    p = tuple([-1] + [0] * (n - 1) + [1])
    for d in range(1, n):
        if n % d == 0:
            p, r = divide(p, cyclo(d))
            assert not any(r)
    return p


def check_time(n, classes):
    """Compute |n|^8 times the mean phase for all two-half-grid targets.

    Take representatives from C and h+C', h=(1/2,...,1/2).
    Each source coordinate has n translates modulo 2n.
    The phase with doubled coordinate difference j is zeta_(8n)^((j-4r)^2).
    """
    assert n > 0
    N = 8 * n

    def phase(j):
        a = [0] * N
        for r in range(n):
            a[(j - 4 * r) ** 2 % N] += 1
        return a

    def mul(a, b):
        c = [0] * N
        for i, x in enumerate(a):
            if not x:
                continue
            for j, y in enumerate(b):
                c[(i + j) % N] += x * y
        return c

    u, v, w = phase(0), phase(1), phase(2)
    assert phase(-2) == w and phase(-1) == phase(3) == phase(-3) == v

    def powers(a):
        l = [[1] + [0] * (N - 1)]
        for _ in range(16):
            l.append(mul(l[-1], a))
        return l

    U, V, W = [powers(a) for a in (u, v, w)]
    same = [mul(U[16 - k], W[k]) for k in range(17)]
    for occupied, parity, counts in classes:
        # Same-half sources have integer coordinate differences.
        # All opposite-half sources give the middle Gauss factor in every coordinate.
        target = int(occupied) if n % 2 == 0 else None
        numerator = [
            2048 * V[16][j] + sum(counts[k] * same[k][j] for k in range(17)) for j in range(N)
        ]
        denominator = 65536 * n**8  # n^8 /(2n)^16
        if n % 2 == 0:
            numerator[0] -= denominator * target
        else:
            numerator[0] -= (1 - parity) * (denominator // 16)
        rem = divide(numerator, cyclo(N))[1]
        assert not any(rem)
    # Negative times follow by conjugation.


def main():
    c1 = even_code(list(range(16)))
    c2 = even_code([1, 0] + list(range(2, 16)))
    assert set(c1) - set(c2) and 0 in c2  # obstruction to additive closure
    classes = weight_distributions(c1)
    assert classes == weight_distributions(c2)
    print("Nonlattice example, codes and two Walsh supports PASS")
    print("All 131072 targets of Z^16 and h+Z^16 modulo 2Z^16 PASS for coset types")
    for n in range(1, 25):
        check_time(n, classes)
    print("Times +/-1 through +/-24 PASS in Z[zeta_(8|n|)]")
    print("Even times recover membership. Odd times give 1/16 on D16+ and 0 on its other parity.")


if __name__ == "__main__":
    main()
