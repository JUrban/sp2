"""Axial means by direct integer formulas and Bernstein bounds on the odd-distance cost."""

from pathlib import Path
import json
from math import comb, isqrt, lcm

here = Path(__file__).resolve().parent
ann = here.parents[3] / "solo16/annulus"
rec = json.loads((ann / "wide/lines.json").read_text())
assert rec["n"] == 16 and rec["denom"] == 10**12
Q = rec["rows"]
assert len(Q) == 97 and all(len(r) == 4 for r in Q)
shifts = json.loads((here / "shift.json").read_text())
assert all(isinstance(z, int) for row in shifts for z in row)
assert all(b > 0 and w >= 0 for t, b, w in shifts) and sum(w for t, b, w in shifts) <= 3560000

L = 1 << 23
E = 1 << 100
den = 64 * L**2
unit = 10**12 * 3 * L * den**3
denoms = [32 * (7 + i) * (8 + i) * 2**i for i in range(7)]
normal = lcm(*denoms)
poly = [3003 * (-1) ** i * comb(6, i) * (normal // a) for i, a in enumerate(denoms)]


def blich(e, b, a, A, u, v):
    # Constant term with factor 16 L. Bound from below.
    d = 16 * L - 8 * A - ((e * e + b * b) * L // 2) - max(e * u, e * v)
    z = b * isqrt(max(0, 16 * a * L - max(u * u, v * v)))
    p = z - abs(d)
    m = max(0, d) * E
    if p > 0:
        h = poly[-1]
        power = 1
        for c in poly[-2::-1]:
            power *= z
            h = h * p + c * power
        assert h > 0
        m += E * (p**8) * h // (normal * z**13)
    # m is lower, scaled by 16 L E
    return m


def cubic(a, k, y, z):
    p = 16 * a - k * L
    assert 0 <= p <= L and 160 <= k <= 255 and 0 <= y <= z
    vals = [c * (L - p) + d * p for c, d in zip(Q[k - 160], Q[k - 159])]
    a, b, c, d = vals
    a *= 3 * den**3
    b *= den**2
    c *= den
    d *= 3
    return max(
        0,
        a + y * (3 * b + y * (3 * c + y * d)),
        a + z * (3 * b + z * (3 * c + z * d)),
        a + b * (2 * y + z) + c * y * (y + 2 * z) + d * y * y * z,
        a + b * (y + 2 * z) + c * z * (2 * y + z) + d * y * z * z,
    )


def upper(a, A, u, v):
    if a == A:
        k = min(255, (16 * a) // L)
    else:
        k = (16 * a) // L
    y = max(0, u, -v) ** 2
    z = max(u * u, v * v)
    return max(cubic(a, k, y, z), cubic(A, k, y, z))


def check(j, both, a, A, t, T, depth=0):
    global deepest
    deepest = max(depth, deepest)
    if both:
        if T < a:
            return 0
        u = a + 4 * L - T
        v = min(4 * L, A + 4 * L - t)
    else:
        u, v = t, T
        if A + 4 * L - u < 16 * L:
            return 0
        if max(0, u, -v) ** 2 > 16 * A * L:
            return 0
    assert u <= v
    f = upper(a, A, u, v)
    if both:
        f += (2 - j) * upper(t, T, 8 * L - v, 8 * L - u)
    if f <= 0:
        return 1
    y = sum(w * blich(8 * j - x, b, a, A, u, v) for x, b, w in shifts)
    if f * (16 * L * E * 10**7) <= 4320 * y * unit:
        return 1
    assert depth < 32, (
        j,
        both,
        a / L,
        A / L,
        t / L,
        T / L,
        f / unit,
        y * 4320 / (16 * L * E * 10**7),
    )
    if (A - a) * (1 if both else 4) >= T - t:
        c = (a + A) // 2
        return check(j, both, a, c, t, T, depth + 1) + check(j, both, c, A, t, T, depth + 1)
    c = (t + T) // 2
    return check(j, both, a, A, t, c, depth + 1) + check(j, both, a, A, c, T, depth + 1)


if __name__ == "__main__":
    assert __debug__
    for j in (0, 1):
        for both in (True, False):
            deepest = 0
            cnt = 0
            for k in range(160, 256):
                s = L // 16
                if both:
                    step = s
                    rg = range(k, 256)
                else:
                    step = L // 4
                    rg = range(-16 if j else -64, 16)
                for i in rg:
                    cnt += check(j, both, k * s, (k + 1) * s, i * step, (i + 1) * step)
            print(
                "Copy index",
                j,
                "both low" if both else "first low",
                cnt,
                "pieces, depth",
                deepest,
                flush=True,
            )
    print("All axial envelopes passed")
