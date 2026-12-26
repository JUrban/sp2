
"""Check the supplementary D6 inequalities and density computation."""
if not __debug__:raise RuntimeError('Run with assertions enabled')
from common import *
import pairs,tangent,angular,bonus,clique,fused,sharper,threshold

def density(delta):
    V=arb.pi()**3/6
    base=V*R2**3-M[16,16]/2
    print('base',base,'crop',base+delta)
    upper=V/(base+delta)
    joint=upper*(1-Q(8,10**5))
    print('finite',upper,'with a19',joint)
    return base+delta,upper,joint

def endpoints():
    base,upper,joint=density(Q(3,1000))
    assert base>Q(12911292144812513,10**15)
    assert upper<Q(400247529223963,10**15)
    assert joint<Q(400215509421626,10**15)
    target=3400
    assert min(4178-270,1475+4*1325-2400,
               Q(1399+4178,2)-90+1727,
               1475+1325-1200+1933,1475+2*1325-1200+1727,
               1399+2038,1475+2038,986+2454,
               365+2454+Q(4987,10)+69+comb(79,2)*Q(8,1000))>target
    base,upper,joint=density(Q(target,10**6))
    assert base>Q(12911692144812513,10**15)
    assert upper<Q(400235129686405,10**15)
    assert joint<Q(400203110876030,10**15)

    target=3600
    assert min(4178-270,1475+4*1325-2400,
               Q(1399+4178,2)-90+1727,
               1475+2*1325-1200+1727,
               1399+1933+455,1399+2038+552,
               365+2557+651+comb(79,2)*Q(9,1000))>target
    base,upper,joint=density(Q(target,10**6))
    assert base>Q(12911892144812513,10**15)
    assert upper<Q(400228930205722,10**15)
    assert joint<Q(400196911891305,10**15)

if __name__=='__main__':
    check_data()
    pairs.all_pairs()
    tangent.check()
    bonus.check()
    clique.check()
    angular.check(here/'angular.json')
    sharper.regular()
    sharper.count()
    fused.check()
    threshold.check()
    fused.check(stronger=True)
    endpoints()

