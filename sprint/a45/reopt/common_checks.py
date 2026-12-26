"""Recheck the D5 comparison rows and three angular trials used below."""
from common5 import Q, a44, here, angular
import restricted


def verify():
    if not __debug__:
        raise RuntimeError('Assertions required')
    rows = restricted.verify(here/'larger.json')
    angular.check(a44/'free46.json',46,0,Q(20,100),1500)
    angular.check(a44/'first44.json',44,1,Q(13,1000),1971)
    angular.check(here/'newwide.json',45,2,Q(65,10000),2922,True)
    return rows


if __name__ == '__main__':
    verify()
