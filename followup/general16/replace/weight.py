"""An integer and rational check of the projected moments for both types of center."""

from fractions import Fraction as Q
from kernel import L, P, ROOT, UNIT, at, coeffs, leaves

SCALE = 10**6
TOP = 1414214
CUTOFF = Q(0)
START = 0


def add(p, q):
    v = [0] * max(len(p), len(q))
    for a in (p, q):
        for i, x in enumerate(a):
            v[i] += x
    return v


def mul(p, q):
    v = [0] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            v[i + j] += x * y
    return v


def penalty(c, d):
    v = []
    for z in reversed(P):
        v = add(mul(v, [c, d]), [10 * z])
    return v


def segments(n, a, b):
    # For |v|^2=n use u=|v.e| and a<=t<=b with t>0.
    # Return pieces in u where the stated list of linear arguments
    # gives a lower bound by summing p(argument).
    assert 0 <= a < b and n in (2, 4)
    hi = Q(TOP, SCALE) if n == 2 else Q(2)
    if a > 0:
        hi = min(hi, n / (2 * a))
    if n == 4:
        # Only the closer point can count. For u>b/2 the deficit t(2u-t)
        # is strictly positive even with a=0, allowing p(0) as a lower bound.
        if CUTOFF and not a:
            return [(Q(0), hi, [])]
        cut = b / 2 + (CUTOFF / (2 * a) if a else 0)
        if cut >= hi:
            return [(Q(0), hi, [])]
        return [(Q(0), cut, []), (cut, hi, [(-a * b, 2 * a)])]
    # The other frame is used only at squared length two.
    # For the closer and farther point use 2-b^2+2au and 2-b^2-2bu.
    terms = [(2 - b * b, 2 * a), (2 - b * b, -2 * b)]
    cuts = [Q(0), hi]
    for c, d in terms:
        if d and 0 < (CUTOFF - c) / d < hi:
            cuts.append((CUTOFF - c) / d)
    cuts.sort()
    out = []
    for lo, hi in zip(cuts, cuts[1:]):
        if lo < hi:
            out.append((lo, hi, [(c, d) for c, d in terms if c + d * (lo + hi) / 2 > CUTOFF]))
    return out


def bounds(who, a, b, coefs):
    if who == "B":
        assert len(coefs) == 4 and 4 - b * b > CUTOFF
        return [10 * at(P, 4 - b * b) + sum(u * v for u, v in zip(coefs, [2160, 540, 360, 360]))]
    assert who == "V" and len(coefs) == 7
    return [
        sum(u * v for u, v in zip(coefs, [16, 2, 4 * s, 1920, 480, 336 - 96 * s, 360 - 240 * s]))
        for s in (Q(1, 16), Q(1))
    ]


def check(who, a, b, poly):
    # Use the lower-valued side of each jump also at the jump.
    # At u=0,hi, verify directly that a piece does not
    # count p(0) where the argument is zero.
    vals = bounds(who, a, b, poly)
    assert min(vals) >= L
    tests = [(4, poly)] if who == "B" else [(2, poly[:3]), (4, poly[3:])]
    total = 0
    for n, r in tests:
        c = [0] * 8
        for i, v in enumerate(r):
            c[2 * i] = -v
        for lo, hi, terms in segments(n, a, b):
            g = c
            for z, t in terms:
                g = add(g, penalty(z, t))
            total += leaves(coeffs(g, lo, hi))
            for u in [lo, hi]:
                if n == 4:
                    y = (
                        at(P, a * (2 * u - b))
                        if (a * (2 * u - b) > CUTOFF or (not CUTOFF and 2 * u > b))
                        else 0
                    )
                else:
                    y = sum(
                        at(P, z)
                        for z in [2 - b * b + 2 * a * u, 2 - b * b - 2 * b * u]
                        if z > CUTOFF
                    )
                assert at(c, u) + 10 * y >= 0
    return total, min(vals)


def main():
    assert 2 * SCALE**2 < TOP**2
    for typ in ("B", "V"):
        t = START if typ == "B" else 0
        count = total = 0
        low = 2 * max(UNIT, L)
        for row in (ROOT / "moments.txt").read_text().splitlines():
            if row.split()[0] != typ:
                continue
            a, b, *c = map(int, row.split()[1:])
            assert a == t and a < b
            n, v = check(typ, Q(a, SCALE), Q(b, SCALE), c)
            total += n
            count += 1
            low = min(low, v)
            t = b
        assert t == TOP
        print(typ, "intervals", count, "leaves", total, "lower bound in 10^-10", int(low))
    print("verified")


if __name__ == "__main__":
    main()
