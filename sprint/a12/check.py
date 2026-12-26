"""Exact scalar checks for descent.md. This does not formalize the analytic proof."""

from fractions import Fraction as Q
from math import factorial


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def arctan_sum(argument, n):
    return sum((-1) ** j * argument ** (2 * j + 1) / (2 * j + 1)
               for j in range(n))


def constants():
    # arctan(1/2)+arctan(1/3)=pi/4 by the tangent addition law.
    lower = 4 * sum(arctan_sum(Q(1, k), 6) for k in (2, 3))
    upper = 4 * sum(arctan_sum(Q(1, k), 7) for k in (2, 3))
    require(Q(157, 50) < lower < upper < Q(22, 7), 'pi')
    require(upper**2 < 10 and lower**3 / 6 > 5, 'P lower bound')
    require(2 + Q(3, 2) * upper < 7, "D' edges")
    for base, bounds in [(3, [8, 38, 300]), (7, [18, 88])]:
        for k, bound in enumerate(bounds, 1):
            require(base * factorial(k) * Q(5, 2)**k < bound, 'Cauchy')
    # cosh(pi) via pi^2 < 10 and geometric tail from degree 8.
    bound = sum(Q(10**j, factorial(2*j)) for j in range(4))
    bound += Q(10**4, factorial(8)) / (1 - Q(1, 9))
    require(bound < 12, 'cosh(pi)')
    small = 1 / (1 - upper**2 / 128)
    require(small < Q(6, 5), 'cosh(pi/8)')
    require(2 / upper / 25 > Q(1, 100), 'left edge')
    require(lower / 2 / 12**2 > Q(1, 100), 'right edge')
    require(Q(2, 3)**2 < Q(1, 2), 'cos(pi/4)')
    require(Q(2, 3) / (100 * small) > Q(1, 200), 'barrier')
    require(min(Q(5, 11), Q(2, 5)) / 200 >= Q(1, 500), 'short heights')
    extension = Q(1, 10**4)
    require(2 / upper - 38 * extension > Q(1, 2), 'real Z derivative')
    require(Q(1, 2) - 164 * extension >= (1 + extension) / 500,
            'negative s derivative')
    require(Q(1, 4) - 26 * extension >= (1 + extension) / 1000,
            'negative s tail')
    require((1 - 2 / lower)**2 / 2 > Q(1, 18), 'drop at 1')
    require(Q(1, 18) - 9 * Q(1, 20)**2 > Q(1, 20000), 'tail')
    print('PASS  strip, derivative, barrier and tail constants')


def tilts():
    for k in (1, 2, 3):
        require(2 * factorial(k) * 200**k * 10**20 < 10**28,
                'real-part Fourier estimate')
    for epsilon, derivative in [(Q(1, 10**70), 10**28),
                                (Q(1, 10**25), 10**10)]:
        require((154000 * derivative)**8 * epsilon**5 < 1,
                'short heights perturbation')
        require((2 * 10**20 + 12 * derivative) * epsilon < Q(1, 40000),
                'large heights perturbation')
    e = Q(1, 10**25)
    require((176 + 2 * 10**10) * e < 1, 'left endpoint')
    require(5 * Q(8, 5) + Q(1, 2) < 9, 'endpoint derivative')
    require((10**10)**8 * e**3 < 6**8, 'local derivative')
    require(24**4 * e < Q(3, 4)**4, 'right endpoint')
    require(Q(88, 6) * 8 + 2 * 10**10 < 3 * 10**10, 'minimum')
    b = Q(1, 10**16)
    require((20252 * 1000)**100 * b**57 < 1, 'Poisson short heights')
    require(Q(1, 10**6) + 24 * b < Q(1, 40000), 'Poisson tail')
    print('PASS  analytic, rational and Poisson applications')


if __name__ == '__main__':
    constants()
    tilts()
