"""A 47-parameter lift at degree sixteen."""

from fractions import Fraction as Q
import sys
from pathlib import Path

here = Path(__file__).resolve().parent
sys.path[:0] = [str(here), str(here.parent)]
from mobius import uniform, triangle_indices, build
from singular import check
from upper import coefficients


N = 8270
DATA = [
    20169255,
    4404339112117,
    561299521306,
    26897188630,
    46957798982,
    2407339132902,
    473143042392,
    1443669382037,
    -27082041926,
    -22002784066,
    711105782159,
    40967376047,
    -9240829986,
    -5598505183,
    29816704668,
    -30294530326,
    766287306388,
    610016323,
    -13048450151,
    6695538624,
    -19151223406,
    14286335648,
    12200158362,
    -32333818132,
    -47440631,
    -4596179934,
    21596547171,
    1105749636,
    1446914049,
    -1332890155,
    12788786064,
    7676211209,
    -3134658222,
    566906141,
    -3701670607,
    -2605519920,
    -3121966202,
    -6099445431,
    6450273095,
    7322275819,
    -6196876392,
    2819222362,
    -2676092592,
    22606047945,
    1205745428,
    7427281764,
    5674839553,
]


def prepare():
    V = DATA[:8]
    W = DATA[8:]
    assert min(V) >= 0
    H = []
    for j in range(17):
        a = coefficients({j: 1})
        H.append(uniform(j) + sum(w * u for w, u in zip(V, a[9:])) / Q(10**12 * N))
    T = {t: Q(w, 10**20) for t, w in zip(triangle_indices(16, -16), W, strict=True)}
    return build(N, H, T, -16)


if __name__ == "__main__":
    L = prepare()
    assert L.d == L.d1 == 16 and L.N == 8270
    check(L)
    print("PASS", L.d, L.N)
