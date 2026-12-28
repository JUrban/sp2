"""Reproduce the constant comparisons in the variable-width coupon proof."""

from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Enable assertions")

E = Q(1, 25)
a = Q(9, 1000)
assert E + E**2 < Q(".05") and a + a**2 < Q(".01")
assert Q(1, 30) + 7 * E / 30 > E and Q(1, 16) > E
l, h, u = map(Q, [".9899", "1.009", ".0091"])
assert 1 - Q(".01") - a * a / 4 >= l and h >= 1 + a and u >= a + a * a / 4
c = u / l
assert 1 - 15 * c > 0 and 30 * (1 - c) / (1 - 15 * c) < 36
assert 1 - l / (2 * h + 68 * u) < Q(".64")
print("Projector bound", 1 - l / (2 * h + 68 * u))


def line(t):
    return t / 8 - Q(3, 160)


def bound(t):
    return 35 - 19 * (t - Q(".005")) / Q(".64")


t = Q(".65")
assert line(Q(".15")) == 0 and line(t) == Q(1, 16)
assert bound(t) < 16 and bound(t) / 8 > 19 * line(t) / Q(".64")
print("At the cap", line(t) * bound(t))

assert Q(10, 9) + E / Q("1.6") < Q("1.14")
assert 1 - (1 - Q("1.14") * E) / Q("1.2") < Q(".205")
previous = None
for b in map(Q, [".33", ".4", ".5", ".6", ".75", "1", "1.25", "1.5"]):
    f = 2 * b / (15 * (1 + b) ** 2)
    s = ((1 - 2 * b) / 15 + b * b) / (1 + b) ** 2
    assert 0 < s < 1 and f + s / 10 < Q(1, 10)
    if previous is None:
        d = Q(-1, 5)
    else:
        f0, s0 = previous
        assert s > s0
        d = (f0 - f) / (s - s0)
    previous = f, s
    c = Q("1.14") * ((b + Q(".205")) / (1 + b)) ** 2
    assert f + s * d > E * c
    print("b", b, "D lower", d, "angular margin", f + s * d - E * c)
print("All comparisons passed")
