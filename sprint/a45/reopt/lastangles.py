"""Final angular comparisons in dimension five."""
from common5 import Q, a44, here, angular


def verify():
    if not __debug__:
        raise RuntimeError('Assertions required')
    angular.check(a44/'free43.json',43,0,Q(54,10000),295)
    angular.check(here/'newfirst3.json',45,1,Q(24,10000),1633)
    angular.check(here/'newwide2.json',45,2,Q(47,10000),3062)
    angular.check(here/'both8.json',45,2,Q(195,100000),4598)


if __name__ == '__main__':
    verify()
