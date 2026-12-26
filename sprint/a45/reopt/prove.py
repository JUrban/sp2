"""Refinement of the verified a44 D5 bound, reusing its free angular trials."""
from common5 import Q, a44, here, angular, radial, graph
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
    rows = restricted.verify()
    free = {43: 251, 44: 357, 45: Q(45*357,43), 46: 1241}
    first = {}
    first[44] = angular.check(a44/'first44.json',44,1,Q(30,1000),1746)
    first[45] = angular.check(a44/'first45.json',45,1,Q(10,1000),1293)
    wide = angular.check(a44/'wide45.json',45,2,Q(7,1000),2804,True)
    both = angular.check(here/'both4.json',45,2,Q(32,10000),4261)
    lower = combine(*original,rows,free,first,wide,both)
    print('minimum',float(lower))
    assert lower > 5300
    V = 8*arb.pi()**2/15
    C = radius**5*V-loss+Q(5300,10**6)
    assert C > arb(Q(1044027184706035,10**14))
    assert V/C < arb(Q(504181221621776,10**15))
    assert V/C*Q(124999,125000) < arb(Q(504177188172003,10**15))
    print('crop',C)
    print('alone',V/C)
    print('p=8e-6',V/C*Q(124999,125000))


if __name__ == '__main__':
    verify()
