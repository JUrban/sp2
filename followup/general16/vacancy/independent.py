"""Alternative exact check of both squared-radius tails in pure Python.

Use a different subdivision, rounding each individual cost upward. Encode
the coefficients along one axis as the digits of a large integer. Compute
a generating function with labels chosen on entry, advancing one sorted
coordinate at a time. This does not read or call the primary check.
"""

from math import comb

N = 72
# N**16 < 2**100. At j coordinates there are at most
# comb(n,j)*N**j partial tuples, at most (1+N)**16.
width = 104
assert (1 + N) ** 16 < 1 << width
mask = (1 << width) - 1


def hist(n, p, q):
    # table[j][x] contains the polynomial in the other cost y.
    # A row's y**k is encoded by a bit shift of width*k.
    table = [dict() for _ in range(n + 1)]
    table[0][0] = 1

    def up(t):
        return (t * t + N - 1) // N

    for a in range(N):
        # Fill the bin [a/N,(a+1)/N] using old rows of smaller index.
        x0, y0 = up(a + 1), up(N - a)
        for end in reversed(range(1, n + 1)):
            dest = table[end]
            dx = up(2 * N - a) - x0 if p and end == n else 0
            for prev in range(end):
                num = end - prev
                shift = num * x0 + dx
                exp = num * y0
                if q and prev == 0:
                    exp += up(N + 1 + a) - y0
                exp *= width
                choices = comb(n - prev, num)
                for x, row in table[prev].items():
                    key = x + shift
                    dest[key] = dest.get(key, 0) + ((row * choices) << exp)

    result = [0] * ((n + 3) * N + 1)
    for x, row in table[n].items():
        y = 0
        while row:
            result[min(x, y)] += row & mask
            row >>= width
            y += 1
    assert sum(result) == N**n
    return result


def combined(n):
    # Exchange integer and half-integer alternatives by t -> 1-t.
    a = hist(n, 0, 0)
    b = hist(n, 0, 1)
    c = hist(n, 1, 1)
    return [x + 2 * y + z for x, y, z in zip(a, b, c)]


def check(n):
    h = combined(n)
    if n == 8:
        h2 = [0] * (2 * len(h))
        for i, x in enumerate(h):
            for j, y in enumerate(h):
                h2[i + j] += x * y
        h = h2
    tail = sum(x for i, x in enumerate(h) if 20 * i > 31 * 4 * N)
    print(n, tail, "/", sum(h), flush=True)
    assert 100 * tail < sum(h)


if __name__ == "__main__":
    assert __debug__
    check(8)
    check(16)
    print("PASS")
