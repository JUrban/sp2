"""Reproduce the additional D5 inequalities, assuming a44's Li and cap checks."""
from angular import check,here,regular
from graph import base,graph
from core import matrices,arb,radius,loss,Q
import radial,priced

def verify():
    matrices()
    regular()
    graph()
    radial.verify()
    priced.verify()
    u=check(here/'g8_44.json',44,False,Q(4,1000),357)
    v=check(here/'g10_45.json',45,True,Q(12,1000),Q(19616,10))
    a,b=base(44)+u,base(45)+45*u/43
    assert a>842 and b>1236
    gains=[6400,3068+a,190+base(45)+v,2951+b,
           5000,2437+a,2159+b,3798-90,3193+a-90,4041-270]
    print('gains',[float(g) for g in gains])
    assert min(gains)>3014
    V=8*arb.pi()**2/15
    C=radius**5*V-loss+Q(3014,10**6)
    assert C>arb(Q(1043798584706035,10**14))
    assert V/C<arb(Q(504291641226623,10**15))
    assert V/C*Q(124999,125000)<arb(Q(504287606893493,10**15))
    print('crop',C)
    print('alone',V/C)
    print('p=8e-6',V/C*Q(124999,125000))
if __name__=='__main__':verify()
