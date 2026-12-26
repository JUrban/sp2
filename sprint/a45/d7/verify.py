"""Refinement of the Hesse local inequality in dimension seven."""
if not __debug__:raise RuntimeError('Assertions required')
from common import *
import radial,triples
def endpoint(gain):
    Q7=R2
    loss=Q(comb(2000,3),2)*(Q7-1-4/(12-breaks[3]**2))**5
    V=16*arb.pi()**3/105
    L=V*arb(Q7).sqrt()**7-theta-loss-p[0]+Q(gain,10**6)
    H=(4*arb.pi()/7).sqrt()**7*Q(16803837047543,200000000000000)
    rhs=Q(999085,10**6)
    assert L>0 and H>0
    delta=2*V*rhs/(L+(L**2+4*H*rhs).sqrt())
    print('volume gain',gain,'millionths, density',delta)
    if gain==440:assert delta<Q(316164467986471,10**15)
    return delta
if __name__=='__main__':
    check_data()
    radial.check()
    for s in range(3):triples.check(s,Q(1,1000))
    endpoint(440)
