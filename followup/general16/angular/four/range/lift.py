"""Short witnesses with at most seventeen parameters. Standard Python only."""

from fractions import Fraction as Q
import sys
from pathlib import Path

here = Path(__file__).resolve().parent
sys.path[:0] = [str(here), str(here.parent)]
from mobius import initial, uniform, triangle_indices, build
from singular import check
from upper import coefficients, verify


def prepare(d):
    if d in (8, 10):
        N, H = initial(d)
        return N, H, {}
    T = {}
    if d == 12:
        N = 8326
        V = [0, 42886587472, 7591112213, 130129]
        s = 10**10
    elif d == 14:
        N = 8313
        V = [0, 43266742955, 6873104283, 51555, 51597, 23445519253]
        s = 10**10
    else:
        assert d == 16
        N = 8100
        V = [
            185647263403,
            4264577683127,
            376169421571,
            274938645039,
            9380057856,
            2389023340314,
            351712420768,
            1648181078610,
        ]
        s = 10**12
        W = [
            22851285266,
            643269307400,
            31443451407,
            59359924650,
            2156821399,
            730046954010,
            31566432553,
            25519136626,
            6411066105,
        ]
        T = {t: Q(w, 10**20) for t, w in zip(triangle_indices(16, 9), W, strict=True)}
    assert len(V) == d - 8 and min(V) >= 0
    H = []
    for j in range(d + 1):
        a = coefficients({j: 1})
        H.append(uniform(j) + sum(w * u for w, u in zip(V, a[9:])) / Q(s * N))
    return N, H, T


def compare(d):
    N, H, T = prepare(d)
    f = verify(d)
    if d == 12:
        assert f < Q(8326950, 1000)
    if d >= 14:
        assert f < Q(8313781, 1000)
    print("new functional", N, d, "triple parameters", len(T), flush=True)
    w = build(N, H, T)
    assert w.d == d and w.d1 == d
    check(w)
    if d in (8, 10):
        assert f == N
    elif d in (12, 14):
        assert N < f < N + 1
    else:
        assert d == 16 and N == 8100
    print("PASS", d, N, flush=True)


if __name__ == "__main__":
    for d in map(int, sys.argv[1:]) if sys.argv[1:] else [8, 10, 12, 14, 16]:
        compare(d)
