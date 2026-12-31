"""Independent check by fixed-point integers and exhaustive price multisets.
Every upper estimate of a rational fraction is rounded outwards.
"""

from itertools import combinations_with_replacement

from functools import cache

scale = 2**29
steps = (1, 2, 4, 8, 16, 32)  # twice the price
cut = 127 * scale // 8


def div(x, y):
    return -(-x // y)


@cache
def intervals(n, r, G):
    a = 1 << G
    d = n * a * a
    k = next(i for i in range(1, 17) if i * i * d >= 256)
    if d == 8:
        k = 8
    elif d == 12:
        k = 6
    elif d == 17:
        k = 5
    elif 29 <= d <= 40:
        k = 4
    elif 65 <= d <= 87:
        k = 3
    # Character ranks satisfy 2p+q>=2r-G.
    top = max(
        div(scale * 256 * 5**p * 3**q, a * 8**p * 4**q)
        for p in range(r + 1)
        for q in [max(0, 2 * r - G - 2 * p)]
    )
    return min(div(scale * 256, a * k), top)


def table(n, r, G, t):
    return [
        min(div(scale * 256 * 3 ** (t - i), 2 ** (G + i) * 4 ** (t - i)), intervals(n, r, G + i))
        for i in range(t + 1)
    ] + [0]


def check():
    count = [0] * 4
    # Also check a wider parameter box.
    for n in range(1, 321):
        if not n % 4:
            continue
        L = scale if n % 2 else 2 * scale
        for r in range(9):
            if n == 1 and r <= 6:
                continue
            if r == 0 and n != 2:
                continue
            R = L * (2 + r) // 2
            limit = cut * cut * n if r else 21**2 * scale**2 + 1
            if not r:
                R = 0
            for G in range(8):
                if n * 4**G % 4 in (2, 3):
                    continue
                for t in range(9):
                    caps = table(n, r, G, t)
                    count[0] += 1
                    if (caps[0] + scale * (2 + t) // 2 + R) ** 2 < limit:
                        continue
                    count[1] += 1

                    def test(xs):
                        count[2] += 1
                        A = caps[0]
                        D = 0
                        y = 0
                        for j, x in enumerate(xs):
                            # First bound the mass left by this prefix.
                            y += x * scale // 2
                            if x != 32:
                                A = min(A, max(x * scale, caps[j + 1] + y))
                            # Then count all the rejected mass.
                            D += scale // (2 * x)
                        if xs:
                            D += scale * (1 + int(G > 0)) // (4 * xs[0])
                        if (A + D + R) ** 2 < limit:
                            return
                        # Enumerate upper caps at the outer selection.
                        count[3] += 1
                        for seq in combinations_with_replacement(steps, r + 1):
                            room = A + D
                            if seq[-1] < 32:
                                room = min(room, L * max(sum(seq), 2 * seq[-1]) // 2)
                            cost = L // (2 * seq[0]) + sum(L // (2 * x) for x in seq)
                            assert (room + cost) ** 2 < limit, (n, r, G, t, xs, seq)

                    if t == G == 0:
                        test(())
                    else:
                        for xs in combinations_with_replacement(steps, t + 1):
                            test(xs)
    print("cells, refined, price lists, outer reruns", *count)


if __name__ == "__main__":
    check()
