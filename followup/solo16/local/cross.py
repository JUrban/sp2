"""Check the constants again using Arb intervals and the Gaussian moment recurrence."""

from flint import arb, ctx

ctx.prec = 200
pi = arb.pi()
h = arb(1) / 2


def check(condition):
    if not condition:
        raise ArithmeticError("interval comparison failed")


def small_and_large():
    t = (-pi).exp()
    check(t < arb(".044"))
    r = 1 + 2 * t**4 / (1 - t**4)
    i = 2 * t / (1 - t**8)
    check(r < arb("1.00001") and i < arb(".089"))
    check(1 - 6 * r**2 * i**2 > arb(".95"))
    check(64 * 8 / (3 * arb(".95") ** 4) < 220)
    v = (-pi / 4).exp()
    check(v < arb(".456"))
    a = 1 - v**2 - v**6 / (1 - v**6)
    check(a > arb(".78") and 8 * arb(".78") ** 4 > arb("2.9"))
    check((1 + pi) / arb("2.9") ** 3 < arb(".20"))


def amplitude(x):
    # Gaussian integrals I_j, with common exponential exp(-pi*x) divided out.
    # Integration by parts applied to t^(j+1/2) for j=0,...,6.
    prev, now = arb(2), 1 / x
    for j in range(7):
        prev, now = now, (prev / 4 + (j + h) * now / pi) / x**2
    z = (2 * x).sqrt()
    first = 110 * (prev / z + now * z)
    second = arb(".2") * (pi * (x - (x**2 - 3) / 4)).exp() / (pi * (x**2 - 3))
    return (first + second) * 4 / pi * x ** (15 * h)


def main():
    small_and_large()
    for rad, cap, target, twice in [
        ("5.6", 24, ".41", False),
        (6, 14, ".11", False),
        (8, 9, ".001", False),
        (32, 4, ".00015", True),
    ]:
        x = arb(rad)
        amp = amplitude(x)
        check(amp < cap)
        value = (pi + 15 * h / x) / (pi - (16 * (1 + twice) - 15 * h) / x)
        for t in [x, x + 29] if twice else [x]:
            value *= 18 * (1 + t**2 / 2) ** 8
        value *= cap * (-pi * x).exp() / x ** (15 * h)
        print(rad, amp.str(12), value.str(12))
        check(value < arb(target))
    check(arb(".025") ** 2 / (2 * arb("1.11")) > arb(".00015"))
    print("All interval checks pass.")


if __name__ == "__main__":
    main()
