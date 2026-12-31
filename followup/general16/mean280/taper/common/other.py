"""Independent interval check using the unsimplified expression with python-flint."""

from flint import arb, fmpq as Q, ctx


def interval(a, b):
    return arb((a + b) / 2, (b - a) / 2)


def good(a, b, c, d, target):
    h = interval(a, b)
    m = interval(c, d)
    r = (1 - m).sqrt()
    k = (1 + m).sqrt()
    v = (1 - h).sqrt()
    B = r**2 / (r + v)
    G = 2 * r / ((1 + h).sqrt() * r + k * v)

    for t in (Q(0), Q(1, 7)):
        L = 1 - t
        S = G**2 - (1 + t) * B**2
        diff = B - k * G / 2
        S += 2 * (1 + t) / L * diff * diff
        if not (S < target * L):
            return False
    return True


def verify(a, b, c, d, target, level=0):
    assert level <= 12
    if good(a, b, c, d, target):
        return 1
    m, n = (a + b) / 2, (c + d) / 2
    return sum(
        verify(x, y, z, w, target, level + 1)
        for x, y in ((a, m), (m, b))
        for z, w in ((c, n), (n, d))
    )


if __name__ == "__main__":
    ctx.prec = 100
    # Deliberately enlarge the intervals for a fresh test.
    print("short", verify(Q(0), Q(731, 1000), Q(109, 1000), Q(183, 1000), Q(9, 11)))
    print("long", verify(Q(0), Q(771, 1000), Q(0), Q(126, 1000), Q(7, 8)))
