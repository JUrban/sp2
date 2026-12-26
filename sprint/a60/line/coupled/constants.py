"""Small rational inequalities for gap.md and words.md."""
from fractions import Fraction as Q
if not __debug__:
    raise RuntimeError("Enable assertions")

eps=Q(1,10**6)
mu=Q(1,3600)
delta=Q(4,1000)
assert Q(1,3)-3*mu > Q(23,40)**2
assert 1-18*mu/(Q(102,25)-4)==Q(15,16)
assert 18*mu*16/15 < Q(75,1000)**2
assert 2*18*mu/(1-2*Q(75,1000)) < 3*delta
assert Q(16,3)+9*delta < 6-mu and 3*delta+4*mu<4*delta
m=(Q(11,9)+8*delta)/2
for lo,hi in [(630,300),(300,30),(30,17)]:
    assert m<Q(lo,1000)
    m=8*delta/(2-3*Q(lo,1000))
    assert m<Q(hi,1000)
g=lambda t:t*(1+t)/2
assert Q(2,3)+Q(34,1000)*5/3 < Q(73,100)
assert 3*g(Q(73,100))<Q(19,10)
assert Q(139,10)+mu+9*delta/2<Q(1392,100)<14-420*eps
assert 72*42*eps<Q(1,300) and 6*42*eps<mu
print('Three-point and span constants passed')

d=Q(16,9)
W=lambda t:(d+4)*t*t/(d+4*t)
p=lambda t:2*(1-W(t)-W(1-t))
C=Q(7,3)+20*eps
R=lambda c,t:5-c-4*(1-t)**2-eps
cost=[Q(k,20)**2 for k in range(11)] + [Q(v,10000) for v in
       (3035,3650,4325,5050,6050,7400,8300,8950,9500,10000)]
for b,c in [(0,Q(11,9)),(3,0)]:
    for t in (0,Q(1,2)):
        assert (6+b)*t*t<3-c+2*t-eps
for t in (Q(1,2),Q(3,4)):
    assert 6*t*t<R(Q(11,9),t)
t=Q(3,4)
assert (R(0,t)/t**2-Q(3,2))*p(t)==Q(1029554,390625)>C
for L,U,A,B,H,j0,j3 in [(15,17,25,27,Q(3177,1595584),19,695),
                       (17,18,10,10,Q(25483,3450500),454,906)]:
    l,r,a,b=Q(L,20),Q(U,20),Q(A,100),Q(B,100)
    assert min(cost[j]-(1+a)*Q(j,20)**2+b*p(Q(j,20)) for j in range(1,U+1))==H
    assert H>0
    for n,c,j in [(0,Q(11,9),j0),(3,0,j3)]:
        M=a*R(c,l)-b*C+n*min(0,g(r)-(1+a)*r*r+b*p(r)/2)-4*(1-l)**2
        assert M>Q(j,10000)
for k in range(18,21):
    t=Q(k,20)
    assert min(cost[k],g(t))-t*t>=4*(1-t)**2
print('Word block constants passed')
