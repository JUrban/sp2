"""Exact scalar checks for descent.md, poisson.md and slit.md. This does not formalize the analytic proof."""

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


def poisson_endpoint():
    b = Q(1, 10**8)
    require(3 * Q(157, 50) > 9 * (1 + 2*b), 'cosh argument')
    require(9**8 >= 1000 * factorial(8), 'cosh lower')
    require(10 * Q(1001, 1000) / Q(999, 1000)**2 < 11, 'Poisson curvature')
    require(Q(999, 1000) / (2 * Q(1001, 1000)**2) > Q('.4'), 'Poisson slope')
    require(Q(1, 500) - Q(11, 10**6) - 456*b >= Q('.0019'), 'initial slope')
    require(Q(1, 1000) - Q(1, 10**6) - 72*b >= Q('.0009'), 'initial tail')
    require(Q('.0019') - Q('.001') >= 10**4 * b / 20, 'slope outside edge')
    require(Q('.0009') - Q('.0005') >= 10**4 * b / 40, 'tail outside edge')
    require(Q(5, 13) - Q(300, 10**4) > Q('.3'), 'edge slope')
    require(Q('.4') * Q('.3') / 2 >= Q(1, 20), 'edge margin')
    require(Q(7, 11) - 2*b > Q(1, 2), 'high interval')
    require(Q(16 * 3 * 8, 9) < 7**2, 'high excess')
    print('PASS  endpoint Poisson saddle and high cutoff')


def conversion():
    rho = Q(1, 10**8)
    b = rho**2
    require(1400 * (1 + 2*rho) < 1500, 'local J')
    require(2 + 76 * Q(2, 3) < 60 and 19 * Q(2, 3) < 13, 'q0')
    require(60 * rho < 12000 and 12000*rho < Q('.001'), 'xi')
    require(13 * Q('1.001') < 14, 'tangent slope')
    require((Q('.5') + 12000*rho) * Q('1.001') < 1, 'tangent value')
    require(61 * rho < 1, 'left exponent')
    require(200 * rho < 1, 'real derivative')
    require((Q(10009**2, 2) + 120) * rho < 1, 'saddle margin')
    require(1 + 19 * Q(2, 3) < 14 and 14*rho < 12000, 't1')
    # log 2 = 2 atanh(1/3), positive series with geometric tail.
    log_upper = sum(Q(2, (2*j+1) * 3**(2*j+1)) for j in range(10))
    log_upper += Q(2, 21 * 3**21) * Q(9, 8)
    b = Q('1.265e-27')
    require(b < Q('4e-14')**2, 'example sqrt')
    require((1 - 12000*Q('4e-14')) * b / (2*log_upper) > Q('9.125e-28'),
            'bit gain')
    print('PASS  improved conversion and bit gain from the stated arc')


def cosh_bounds(x):
    terms = [x**(2*j) / factorial(2*j) for j in range(41)]
    ratio = x*x / (81 * 82)
    require(0 < ratio < 1, 'geometric ratio')
    return sum(terms), sum(terms[:-1]) + terms[-1] / (1-ratio)


def slit():
    lo, hi = Q('3.14159265358'), Q('3.14159265360')
    require(lo < 4 * sum(arctan_sum(Q(1, k), 20) for k in (2, 3)),
            'pi lower bound')
    require(hi > 4 * sum(arctan_sum(Q(1, k), 21) for k in (2, 3)),
            'pi upper bound')
    b = Q('2e-10')
    rho = Q('1.415e-5')
    ymin = Q('3.7')
    amin = cosh_bounds(ymin * lo)[0]
    require(amin > 54000 and hi * Q('.318') / (2*amin**2) < b < rho**2,
            'slit parameters')
    require(cosh_bounds(Q('1.1') * hi)[1] < 18, 'trigonometric bounds')
    require(36 / (Q('.999') * Q('1.999')) < 20, 'slit derivative')
    require(Q('1.00001') + Q('.002') + 60*rho < Q('1.01'), 'tilt derivative')
    require(Q('.002') - (4000+154)*b > Q('.0019'), 'slit local')
    require(Q('.0009') * Q('1e-4') > b/10, 'slit away from endpoint')
    require(Q('.135') > Q('.1') and Q('.9') * Q('.3') / 2 == Q('.135'),
            'slit endpoint')
    require(Q('12e-6') + 6*Q('2.02')*b < Q('1.3e-5') < Q(1, 40000)-b/20,
            'slit tail')
    require(cosh_bounds(Q('1.301'))[1] * 2 - Q(1, 4) < ymin,
            'slit log margin')
    # Here exp(-1.301) > 1/4, using cosh(1.301) < 2.
    require(cosh_bounds(Q('1.301'))[1] < 2, 'auxiliary exp bound')
    t = Q('9e-6')
    require(sum((lo*ymin)**j/factorial(j) for j in range(50)) * t > 1,
            'midline tail')
    margin = 2/hi - ((2*ymin+1)*t*t + t/2 + 2*ymin**2*t/(1-2*ymin*t))
    require(margin > Q('.6361'), 'slit sign margin')
    require(8*rho < Q('.002') and 100*rho < Q('.002'), 'scaled penalty')
    require(80*(2*rho + Q('.3')) < 25, 'slit left U')
    require((Q('.5') + 100*rho) * Q('1.002') < 1 and 13*Q('1.002') < 14,
            'slit tangent estimate')
    require(20061*rho < 1 and 2512*rho < 1, 'slit strict margin')
    require(2/hi * (1-b) > Q('.6366'), 'normalized separation')
    log_upper = sum(Q(2, (2*j+1) * 3**(2*j+1)) for j in range(10))
    log_upper += Q(2, 21 * 3**21) * Q(9, 8)
    for y, root, gain in [(Q('4.0222'), Q('4.60e-6'), Q('1.5239e-11')),
                          (Q('4.2943'), Q('1.96e-6'), Q('2.7579e-12'))]:
        ratio = y - 1/(4*y)
        if y < Q('4.1'):
            require(ratio > Q('3.96'), 'two-direction threshold')
        else:
            require(ratio > 2 and (ratio-2)**2 > 5, 'two-copy threshold')
        lower = lo * Q('.318') / (2*cosh_bounds(y*hi)[1]**2)
        upper = hi * Q('.318') / (2*cosh_bounds(y*lo)[0]**2)
        require(upper < root**2, 'slit parameter upper bound')
        require(lower*(1-100*root) / (2*log_upper) > gain, 'slit bit gain')
    print('PASS  slit, both endpoint gains and conversion margin')


if __name__ == '__main__':
    constants()
    tilts()
    poisson_endpoint()
    conversion()
    slit()
