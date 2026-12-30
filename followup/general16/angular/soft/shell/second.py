"""Compare the two integer tables against a Clenshaw expansion and polar-form conversion."""

from fractions import Fraction as Q
import sys
import lzma, json
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "record"))
from kr.upper_bounds.kernel import direct, bern_map
from kr.upper_bounds.coupled import diagonal
from kr.upper_bounds.neighbors import adaptive

D = 1 << 29
a = int(sys.argv[3])
assert 0 < a <= 200
d0 = (D * (4000 + a)) // (4000 + 2 * a)
q = Q(d0, D)


def cap(e, i, N):
    left, right = Q(i - 1, 64), Q(i + 1, 64)
    c = 1 - Q(1, e)
    T = 1 / (2 * (q - right) * e * e)
    P = c * c / (2 * (q + right))
    M = Q(1, 2) - P + T
    if M < 0:
        return max(0, min(15, (1 - (q - P) / M) // 1))
    L = q - 1 / (2 * (q + left)) - T
    if L <= 0 or 14 * M * M >= L * L:
        return N - 2
    t = M / L
    b = (1 + t) / (1 + 14 * t)
    return min(N - 2, ((1 - t) * (1 + b) ** 2 / ((2 * b - t) / 14 - t * b * b)) // 1)


def other(data):
    Y = data["Y"]
    d = len(Y) - 1
    N = data["N"]
    m = N - 1
    grid = 1 << 42
    den = (1 << 232) * D ** (2 * d)
    b = [Q(v, 1 << 232) for v in data["b"]]
    rows = [
        [
            [v * d0 ** (i + j) * D ** (2 * d - i - j) for j, v in enumerate(row, i)]
            for i, row in enumerate(block)
        ]
        for block in Y
    ]
    S, A = direct(16, rows, den)
    u = diagonal(16, rows, den, S, A, b, m)
    u[0] += sum(b) + m * Q(1, 2**30)
    L, M = bern_map(2 * d)
    columns = [x / q**i for i, x in enumerate(u)]
    edge = [-((-grid * sum(a * y for a, y in zip(row, columns))) // (3 * m * L)) for row in M]
    # Replace each power in the polar form independently by its value divided by q^degree.
    from kr.upper_bounds.kernel import trans

    L, M = bern_map(d)
    R = [[v * D**i * d0 ** (d - i) for i, v in enumerate(row)] for row in M]
    for i in range(3):
        S = trans(S, d + 1, R)
    div = A * (L * d0**d) ** 3 * m
    volume = [-((-grid * v * (m - 1)) // div) for v in S]
    prices = data["prices"]
    costs = [cap(e, i, N) for e in [16, 64, 256] for i in range(-30, 23)]
    rest = prices[227:299] + list(adaptive(16)) + prices[299:] + [0]
    extra = [len(data["tilt"])] + [v for row in data["tilt"] for v in row] + [0]
    return [d] + volume + edge + [N - 2, 16] + prices[:227] + costs + rest + extra


if __name__ == "__main__":
    data = json.loads(lzma.decompress(Path(sys.argv[1]).read_bytes()))
    got = other(data)
    expected = list(map(int, Path(sys.argv[2]).read_text().split()))
    assert __debug__ and expected == [d0] + got
    print(len(got), "integers match the Clenshaw reconstruction")
