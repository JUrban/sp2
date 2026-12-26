"""Recombine the D5 tests with the last two signed angular refinements."""
from common5 import Q, here, angular, radial, graph
import restricted
from combine import combine
from core import matrices, arb, radius, loss


def verify():
    if not __debug__:
        raise RuntimeError('Assertions required')
    matrices()
    angular.regular()
    graph.graph()
    original = radial.verify()
    rows = restricted.verify(here/'larger.json')
    # Reuse the a44/d5 free trials at 43 and 44, and common_checks.py.
    free = {43: 251, 44: 357, 45: Q(45*357,43), 46: 1500}
    first = {44: 1971, 45: angular.check(here/'newfirst2.json',45,1,Q(8,1000),1500)}
    wide = 2922
    both = angular.check(here/'both7.json',45,2,Q(45,10000),4448)
    lower = combine(*original,rows,free,first,wide,both)
    print('minimum',float(lower))
    assert lower > 5500
    V = 8*arb.pi()**2/15
    C = radius**5*V-loss+Q(5500,10**6)
    assert C > arb(Q(1044047184706035,10**14))
    assert V/C < arb(Q(504171563414197,10**15))
    assert V/C*Q(124999,125000) < arb(Q(504167530041690,10**15))
    print('crop',C)
    print('alone',V/C)
    print('p=8e-6',V/C*Q(124999,125000))


if __name__ == '__main__':
    verify()
