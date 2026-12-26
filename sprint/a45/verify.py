
"""Check the supplementary D6 inequalities and density computation."""
from common import *
import pairs,tangent,angular,bonus

def density(delta):
    V=arb.pi()**3/6
    base=V*R2**3-M[16,16]/2
    print('base',base,'crop',base+delta)
    upper=V/(base+delta)
    joint=upper*(1-Q(8,10**5))
    print('finite',upper,'with a19',joint)
    assert base+delta>Q(12910792144812513,10**15)
    assert upper<Q(400263029726362,10**15)
    assert joint<Q(400231008683984,10**15)
if __name__=='__main__':
    check_data()
    pairs.all_pairs()
    tangent.check()
    bonus.check()
    angular.check(here/'angular.json')
    density(Q(25,10**4))

