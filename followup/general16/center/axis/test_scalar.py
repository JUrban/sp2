"""Short tests of the exact polynomial routines, including infeasible inputs."""

from scalar import P, Q, X, pi_lower, posray, rect, physical_fourier, zonal, check


def reject(test, *args):
    try:
        test(*args)
    except ArithmeticError:
        return
    raise AssertionError("Unexpected sign certification")


def main():
    check(Q(3141592653589793, 10**15) < pi_lower() < Q(3141592653589794, 10**15))
    for j in (1, 100, 10000):
        for k in (1, -1):
            f = (X - j) ** 2 + Q(k, 10**11)
            if k > 0:
                posray(f)
            else:
                reject(posray, f)
    for k in (1, -1):
        p = (X - Q(3, 2)) ** 2 + Q(k, 10**10)
        rows = [p + Q(1, 9), P([Q(-2, 3)]), P([1])]
        if k > 0:
            rect(rows, Q(1), Q(2))
        else:
            reject(rect, rows, Q(1), Q(2))
    check(zonal(1)[1] == (16 * X - 1) / 15)
    p, A, (f, g) = physical_fourier([0, 0], [1])
    check(not p and A == P([1]))
    # x_1^2/4 times the Gaussian. Directly differentiate its transform.
    check(f == P([Q(1, 16)]) and g == (1 - X) / 16)
    for j in range(60):
        physical_fourier([0] * (j + 2), [0] * j + [1])
    print("Scalar self-tests passed")


if __name__ == "__main__":
    main()
