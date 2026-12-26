"""Recombine the D5 tests with the last two angular refinements."""
from math import comb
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
    for key, values in restricted.verify(here/'added.json').items():
        rows.setdefault(key,[]).extend(values)
    # Reuse the a44/d5 free trials at 43 and 44, and strong_angles.py.
    free = {43: 251, 44: 357, 45: Q(45*357,43), 46: 1500}
    # Retain the precise gain from the 45-direction trial in strong_angles.py.
    _, _, h, r = angular.read(here/"newfirst2.json",45,1)
    first = {44: 2050, 45: comb(45,2)*r-45*h-comb(45,3)*Q(22,10000)}
    wide = angular.check(here/'newwide2.json',45,2,Q(70,10000),3014,True)
    both = angular.check(here/'both8.json',45,2,Q(50,10000),4550)
    lower = combine(*original,rows,free,first,wide,both)
    print('minimum',float(lower))
    assert lower > Q(560247,100)
    V = 8*arb.pi()**2/15
    C = radius**5*V-loss+Q(560247,10**8)
    assert C > arb(Q(1044057431706035,10**14))
    assert V/C < arb(Q(504166615174901,10**15))
    assert V/C*Q(124999,125000) < arb(Q(504162581841980,10**15))
    print('crop',C)
    print('alone',V/C)
    print('p=8e-6',V/C*Q(124999,125000))


if __name__ == '__main__':
    verify()
