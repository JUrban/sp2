"""Verify the additional D5 inequalities, assuming a44's Li and cap checks."""
from angular import check,here,regular
from graph import graph
from core import matrices,arb,radius,loss,Q
from cases import combine
import radial,priced

def verify():
    matrices()
    regular()
    graph()
    data=radial.verify()
    priced.verify()
    usual={}
    for n,eps,floor in [(43,9,251),(44,4,357),(46,250,1241)]:
        usual[n]=check(here/f'free{n}.json',n,0,Q(eps,1000),floor)
    usual[45]=45*usual[44]/43
    first={}
    for n,eps,floor in [(44,40,1613),(45,22,1123)]:
        first[n]=check(here/f'first{n}.json',n,1,Q(eps,1000),floor)
    wide=check(here/'wide45.json',45,2,Q(15,1000),2690,True)
    both=check(here/'both45.json',45,2,Q(15,1000),3963)
    lower=combine(*data,usual,first,wide,both)
    print('minimum',float(lower))
    assert lower>5000
    V=8*arb.pi()**2/15
    C=radius**5*V-loss+Q(5000,10**6)
    assert C>arb(Q(1043997184706035,10**14))
    assert V/C<arb(Q(504195709626984,10**15))
    assert V/C*Q(124999,125000)<arb(Q(504191676061307,10**15))
    print('crop',C)
    print('alone',V/C)
    print('p=8e-6',V/C*Q(124999,125000))
if __name__=='__main__':verify()
