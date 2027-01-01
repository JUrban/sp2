"""Exact checks for the nine rows finding an even subset of mass 10.25."""

from fractions import Fraction as Q


def step(s, t, l, u, v, *, g=None, capacity=None):
    s, t, l, u, v = map(Q, (s, t, l, u, v))
    r = t / l
    assert r > 1
    B = 1 / (1 + r * r) if r >= 2 else 1 / (4 * r - 3)
    assert (1 - B) * s >= u and s - 2 * t >= v
    print(s, t, l, "leaves", u, "or", v)
    if g is not None:
        assert u - Q(19, 4 * g) > Q("10.25")
    if capacity is not None:
        b, f = capacity
        assert Q(256, b) + Q(2, f) < v


if __name__ == "__main__":
    assert __debug__
    assert Q("1.415") ** 2 > 2
    step("31.96", "6.15", 4, "21.81", "19.66")
    assert Q("21.81") - Q("1.415") >= Q("20.39")
    # Low degrees lead to denominators at most four, then anchor.
    step("20.39", "2.5", "1.415", "15.37", "15.39", g=1)
    step("15.39", "1.7", "0.708", "13.11", "11.99", g=2)
    step("11.99", 1, "0.158", "11.69", "9.99", g=9, capacity=(27, 18))
    step("11.99", "2.2", "0.354", "11.68", "7.59", g=4, capacity=(36, 8))
    # Large denominator pair, then anchor and test against denominator seven.
    step("15.66", 4, Q(4, 5), "14.38", "7.66", capacity=(35, 20))
    step("15.66", Q(9, 2), Q(4, 3), "14.38", "6.66", capacity=(42, 12))
    step("14.38", Q(3, 2), Q(2, 3), "12", "11.38", g=3)
    step("11.38", "2.4", Q(1, 3), "11.16", "6.58", g=6, capacity=(45, 12))
    print("All degree and terminal comparisons passed.")
