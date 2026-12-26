"""Combine the final D5 angular bounds and the additional marked rows."""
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
    rows = {}
    for family in ('larger','added','last'):
        for key, values in restricted.verify(here/(family+'.json')).items():
            rows.setdefault(key,[]).extend(values)
    # Use a44/d5 for free44, strong_angles.py for free46 and the
    # 44-direction first-shell trial, and lastangles.py for the rest.
    free = {43: 295, 44: 357, 45: Q(45*357,43), 46: 1500}
    _, _, h, r = angular.read(here/'new44.json',44,1)
    first = {44: comb(44,2)*r-44*h-comb(44,3)*Q(18,1000)}
    _, _, h, r = angular.read(here/"newfirst3.json",45,1)
    first[45] = comb(45,2)*r-45*h-comb(45,3)*Q(24,10000)
    lower = combine(*original,rows,free,first,3062,4598)
    print('minimum',float(lower))
    assert lower > Q(565031,100)
    V = 8*arb.pi()**2/15
    C = radius**5*V-loss+Q(565031,10**8)
    assert C > arb(Q(1044062215706035,10**14))
    assert V/C < arb(Q(504164305031836,10**15))
    assert V/C*Q(124999,125000) < arb(Q(504160271717396,10**15))
    print('crop',C)
    print('alone',V/C)
    print('p=8e-6',V/C*Q(124999,125000))


if __name__ == '__main__':
    verify()
