"""Exact angular tests for the D5 gain of 5602.47 millionths."""
from common5 import Q, a44, here, angular


def verify():
    if not __debug__:
        raise RuntimeError('Assertions required')
    angular.check(here/'newfirst2.json',45,1,Q(22,10000),1585)
    angular.check(a44/'free46.json',46,0,Q(20,100),1500)
    angular.check(here/'new44.json',44,1,Q(18,1000),2050)


if __name__ == '__main__':
    verify()
