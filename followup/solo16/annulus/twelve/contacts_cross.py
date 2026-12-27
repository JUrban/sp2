"""Independent check of additional local inequalities. Pure Python."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "six"))
from cross import R, zonal, lin, mul, at, invert, plus, scale, sign, base, certificate


def verify():
    r = scale(R(3, 172), lin([-40, -3, -2, -1, 0, 1, 2]))
    b = invert(16, r, 4)
    a = plus(zonal(16, 5, 4), scale(-R(".38"), zonal(16, 3, 4)), [R(".034")])
    sign(a, -R("3.175"), -2, True)
    assert min(at(a, t) for t in range(-1, 3)) >= 0
    assert b[5] > 1324 and at(r, -4) > 452
    for cut, coeff in [(R(".175"), R(".25")), (R(".58"), R(".525"))]:
        p = plus(scale(coeff * at(r, -4), [-3, -1]), scale(-1, r))
        sign(p, -3 - cut, -3)
    assert min(339 * u + 1324 * u * (R(".62") - R(".034") * (u - 1)) for u in range(5, 13)) > 4319
    assert 13 * 339 > 4319
    n = 4090
    p = lin([0, -2, -1, -1])
    c = invert(16, p, 2)
    u = n * c[0] - 2 * at(p, R(".25"))
    assert u > 0 and u * u > n * 230 * sum(c[i] ** 2 / b[i] for i in range(1, 5))
    p = lin([0, 1, 2, -R("1.84"), -R(".75"), -R(".75")])
    assert R("1.84") ** 2 > 4 * R(".84")
    c = [[R(0)] * 7 for i in range(7)]
    for j, w in enumerate(p):
        for i, k in enumerate(invert(16, [0] * j + [w], 2)):
            c[i][j] = k
    j = plus(scale(n, c[0][::2]), [-2 * w / 2**k for k, w in enumerate(p)])
    f = plus(mul(j, j), *(scale(-n * 230 / b[i], mul(v, v)[::2]) for i, v in enumerate(c) if i))
    for pol in [j, f]:
        sign(pol, R(1, 4), R(".84"), True)
    assert R(".93") + 6 > 0 and (R(".93") + 6) ** 2 > 48
    assert at(r, -4) * (1 - R(".525") * R(".93")) * 19 > 4320
    assert 19 * 230 >= 4090
    A, B, C = certificate()
    shift = scale(R(".00275") * R(3, 4), lin([-3, -2, -1, 0, 1, 2]))
    d = invert(16, shift, 4)
    a = [t - (d[i] if i < len(d) else 0) for i, t in enumerate(A)]
    assert a[0] == A[0] - R(".00275")
    assert all(
        t > 0 and t * C[i] > B[i] ** 2 * (1 if i % 2 == 0 else 24) for i, t in enumerate(a) if i
    )
    f = plus(*(scale(u, p) for u, p in zip(a, base[0])))
    p = at(f, -4)
    assert p > 0
    sign(scale(-1, f), -3, -2)
    sign(plus(scale(p, [-3, -1]), scale(-1, f)), -R("3.58"), -3)
    assert all(at(shift, i) == 0 for i in range(-2, 3))
    # Evaluate the shifted quadratic directly, removing the original constant-block curvature.
    m = 61440
    D = at(f, 4) + p
    E = sum(C)
    for i in range(2, 231):
        n = 4320 - i
        v = (D * n + E * m - n * n * a[0] - m * m * C[0] - 2 * n * m * B[0] + i * i * A[0]) / i
        assert v < R("24.65") and (i == 2 or v < R("20.2"))
    assert v + R(".00275") * n < R("22.4")
    print("All local refinements passed, including every integer deficit from 2 through 230")


if __name__ == "__main__":
    verify()
