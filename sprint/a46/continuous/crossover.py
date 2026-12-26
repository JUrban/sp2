"""Directed angular exclusion where opposite companion comparisons are distant."""
from certificate import *

if __name__=="__main__":
    assert __debug__
    small=Q(12,25)
    assert 2*(v+H)-2<Q(3,20)**2
    assert 2*d+1-2*Q(715,1000)*Q(3,20)-P>small
    assert H-d<small
    for i in range(8):
        a,b=H+Q(i,16),O-Q(i+1,16)
        cyclic([u,v,v,H,H],[[0,T,T,a,b],[T,0,O,2,small],[T,O,0,small,2],
                            [a,2,small,0,H],[b,small,2,H,0]])
    print("Opposite distant companions verified in eight intervals.")
