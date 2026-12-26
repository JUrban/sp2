"""Numerical constants of the analytic estimate at equality."""
from arms_check import *
def verify():
    e0=gap(L[5],U,U//4)
    assert e0+1-gap(L[5],T4,U//4)<6901000
    assert (e0+1-gap(L[5],T4,U//4))*up(r(Z)-1/arb.pi())<500000*A
    assert gap(L[5],U,U//4)>=463647609
    assert gap(T5,U//4,U)>1090000000
    # In the critical range no interior witness of type 2 can precede 5.
    aa=gmin(L[2],M,U,TH,H[2])
    bb=gmin(L[2],M,L[5],T5,sep(2,5))
    assert aa+bb>1260000000
    assert aa+gmin(U,TH,L[5],T5,H[5])>shadow(L[2],Q(25,64))
    # Bound support for positive signed overlap.
    for y,c in [(U//4,U),(U,U//4)]:
        g=gmin(L[5],T5,y,y if y<U else T4,c)
        assert shadow(y,Q(29,100))<g
        assert shadow(y,Q(33,100))-(shadow(T5,Q(33,100))-1)<g
    print('tight comparisons pass')
if __name__=='__main__':verify()
