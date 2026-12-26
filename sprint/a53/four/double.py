"""Small-loss inequalities for two mixed blocks, using exact fractions."""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
if not __debug__:
    raise RuntimeError("Enable Python assertions")
VALUE=(0,1,4,9,16,26,39,54,70,90,100)
T=F(9,10)
# (number of axes shared in this block, cost, number of H mismatches)
A=[(4,F(0),0),(0,F(2),1),(1,F(11,9),0),(0,F(4,3),0)]
B=[(3,F(0),0),(0,F(11,9),0)]
for second,a,C in [(A,F(1,3),F(2,9)),(B,F(4,9),F(4,9))]:
    def p(t):
        return 4*a*(a+2)*t*(1-t)/(a*(a+4)+16*t*(1-t))
    for (b1,c1,h1),(b2,c2,h2) in product(A,second):
        b=b1+b2
        v=4-2*(h1+h2)
        r=7-c1-c2-v
        assert r>=a
        inside=13-4-(4 if second==A else 3)+b
        assert F(inside,4)<=r+v/2
        assert p(T)*((r+v*T)/T**2-F(b,2))>C
    for i,y in enumerate(VALUE[:10]):
        t=F(i,10)
        assert t*t<=F(y,100)<=t
        assert F(y,100)-t*t >= (t*t-a*p(t)/C)/9
    print("Scalar verified for C =",C)
count=0
for ends in combinations_with_replacement(range(21),4):
    shifts=(0,)+ends
    ts=[min(j-i,20+i-j) for i,j in combinations(shifts,2)]
    loss=600-sum(VALUE[t] for t in ts)
    assert loss>=17*max(min(t,10-t) for t in ts)
    count+=1
print(count,"column vertices passed")
