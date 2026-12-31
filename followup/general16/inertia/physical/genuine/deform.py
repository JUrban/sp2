"""Follow the exact Fourier pair along a line varying only 13 spectral masses
and the two interior corrections. Check positivity at its endpoint.
"""

from config_new import pair_root, sys, here
from common import ctx, R, ball, Q, r, field

sys.path.insert(0, str(pair_root))
import check, counts


def different(A, B, u, path=here / "move.txt", freq=Q(".0001")):
    ds = [Q(int(x), 10**50) for x in path.read_text().split()]
    assert len(ds) == 13 and ds[0] == Q("2e-11")
    assert sum(map(abs, ds)) < Q(".00109")
    assert all(abs(d) < Q("2.29e-7") * w for (x, w), d in zip(B, ds[1:]))
    C = [(freq * Q(2, 19), u * ds[0])]
    for i, (x, w) in enumerate(B):
        C.append((x, w + u * ds[i + 1] if i < 12 else w))
    assert all(w > 0 and 0 < x <= check.Z for x, w in C)
    assert sum(w for x, w in C) < 4 * 10**12
    return A, C


def test(u, *args):
    A, B = different(*check.read(), u, *args)
    U, V = check.finite(A, B)
    ctx.prec = 1024
    q = list(counts.coefficients(B, V))
    for h, p, high in [
        (Q(1, 8), 1, 7040),
        (Q(3, 20), 1, 7045),
        (Q(1, 5), 1, 7070),
        (Q(2), 4, 7400),
    ]:
        m = counts.count(A, q, h, p)
        print(h, p, m.str(12))
        assert m < high
        if p == 1:
            low = {7040: 7009, 7045: 7018, 7070: 7031}[high]
            assert low < m < low + 1
    check.exterior(A, U, False)
    check.exterior(B, V, True)


if __name__ == "__main__":
    assert __debug__
    u = 10000 if len(sys.argv) == 1 else int(sys.argv[1])
    print("line parameter", u)
    test(u)
    print("PASS")
