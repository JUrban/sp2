"""Additional directed bounds for the projected test length 1.15."""
from robust import (A, Q, pi, z, one, D, B, C, R2, T, Y, K, rI, slack, inc,
                    charge, gap, lower, root, phi, radius, prove)
assert __debug__
W=Q(23,20)**2
Dsq=Q(1,4)
V=(W,C)
transfer=Q(55,1000)

def runs():
    p=(Q(44,100)**2,rI)
    q=(p[0],B)
    assert root(W)-root(R2)>Q(44,100)
    assert lower(p,p,Dsq)>38*pi/180
    assert lower(q,q,Dsq)>49*pi/180
    assert lower(p,p,W)>100*pi/180
    assert lower(p,q,W)>116*pi/180
    print('run estimates passed')

def exterior(x,y):
    # Both ordinary legs in an interior mixed corner are above W.
    return charge(x[0],radius(x[0],y[0],W))+charge(y[0])+slack<gap(x[1],y[1],W)+transfer

def costs():
    assert charge(W)<Q(138,1000)
    assert lower(V,V,Dsq)>Q(41,100)
    assert lower(V,(W,Q(2)),Dsq)>Q(33,100)
    assert lower(V,(K,W),W)>one
    assert lower(V,(one,T),W)>Q(103,100)
    assert phi(one,R2)+phi(C,R2)<Q(136,100)
    assert phi(one,R2)+phi(W,R2)<Q(144,100)
    assert 2*phi(Y,R2)<Q(141,100)
    assert pi/4+Q(138,1000)+slack<one
    assert 2*(Q(138,1000)+transfer)+slack<Q(41,100)
    assert Q(138,1000)+transfer+slack<Q(33,100)
    assert Q(138,1000)+transfer+Q(399,1000)+slack<gap(C,C,K)
    assert 1/W+(root(T)-D*Q(4,3)+2*z)**2<1
    assert 2*phi(K)<2
    assert phi(K)+phi(W)<Q(141,100)
    assert 2*phi(W)<Q(82,100)
    print('exterior mixed rectangles',prove(exterior,(one,T),(W,C)))
    print('reservations passed')

if __name__=='__main__':
    runs()
    costs()
