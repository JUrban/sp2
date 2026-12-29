"""Height test for half-integral products. First check using polar integrals."""

from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import sys, json

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "order"))
from caps import S, ceil, pi, cosine, Polar, moment


def tail(t):
    if t >= S:
        return 0
    return (1 - moment(Q(t, S)) / moment(Q(1))) / 2


def integrate(lo, stages, n=4000, subs=10):
    c = Q(3, 2)
    L = 200 * subs
    g0, g1 = pi()
    signs = (2, 1, 0, -1)
    BB = [cosine(Q(s), c, c, True) for s in signs]
    DD = [cosine(Q(s), c, c, False) for s in signs]
    # all higher competitors and third products cost at most this
    worst = cosine(Q(2), c, Q(5, 2), False)
    lens = Polar(n)
    A = E = 0
    C = [0] * 4
    for j, (aa, k) in enumerate(stages, lo):
        a = aa * S // 1000
        assert S // 3 < a < S and k >= 1
        T = tail(a)
        B = lens(a, a, BB)
        for i in range(j * subs, (j + 1) * subs):
            top = L * L - i * i
            low = L * L - (i + 1) ** 2
            wh = ceil(g1 * top**6 * (isqrt(top * S * S) + 1), L**13 * S * (k + 1))
            wl = g0 * low**6 * isqrt(low * S * S) // (L**13 * S * (k + 1))
            A += 2 * wl * (T.numerator * S // T.denominator)
            for q, s in enumerate(signs):
                b = isqrt(i * i * (4 - s) * S * S // ((L * L - i * i) * (4 + s)))
                if s == 2:
                    v, w = lens(a, b, [DD[q], worst])
                    E += wh * w
                else:
                    v = lens(a, b, [DD[q]])[0]
                C[q] += ceil(wh * B[q], k) + 2 * wh * v
    # half the probability of both endpoints in the cap
    F = 0
    for i in range(lo * subs, L):
        top = L * L - i * i
        w = ceil(g1 * top**6 * (isqrt(top * S * S) + 1), L**13 * S)
        h = isqrt(i * i * 11 * S * S // (top * 5))
        if h >= S:
            break
        T = tail(h)
        F += w * ceil(T.numerator * S, T.denominator)
    A -= F
    assert A > 0
    return [ceil(S * S * L, 2 * A)] + [ceil(x * 10**9, A) for x in C + [E]]


def main():
    assert __debug__
    seen = set()
    for v, l, u in json.loads((here / "marks.json").read_text()):
        seen.add(v)
        assert l >= 87 and len(u) == 185 - l
        assert all(type(a) == type(k) == int for a, k in u)
        out = integrate(l, u)
        cert = {
            60: [4080, 7880000, 710000, 90500, 3400, 10],
            120: [8700, 3750000, 234000, 29600, 1130, 10],
            47: [3120, 10000000, 1060000, 139000, 5300, 10],
            88: [6170, 5350000, 380000, 48000, 1800, 10],
        }
        print(v, l, *out, flush=True)
        assert all(x <= y for x, y in zip(out, cert[v], strict=True))

    assert seen == set(cert)


if __name__ == "__main__":
    main()
