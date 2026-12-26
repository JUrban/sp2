"""Recheck the angular estimates with integer square roots and rational arithmetic."""
from fractions import Fraction as Q
from math import comb,isqrt

S=10**9
pi_lo=Q(314159,100000)
pi_hi=Q(314160,100000)
def sqrt_lo(x):
    return Q(isqrt(int(x*S*S)),S)

def sqrt_hi(x):
    return sqrt_lo(x)+Q(1,S)

def ceil_scale(x):
    return Q(-(-x*S//1),S)

def w(x):
    if x < Q(9,64):
        return (1-sqrt_lo(1-7*x))/sqrt_lo(7)
    return sqrt_hi(9*x/7)

def valid(l,r,d):
    u,v=l+d,r+d
    if v<=Q(1,16) or (u<=Q(1,16) and r>=Q(15,16)):
        return True
    c=max(2-(w(u)+w(v))**2,1 if u<=Q(1,8) else Q(7,8))
    if v-l>c:
        return False
    z=ceil_scale((2+u+v-c)/(2*sqrt_lo((1+u)*(1+v))))
    if (2+l+r)*pi_lo<4*(1+z) or not 0<=z<1:
        return False
    num=2*sqrt_lo((1+l)*(1+r))-(2+u+v)*z
    if num<=0:
        return False
    wedge=num/(8*sqrt_hi(1-z*z))
    asin=sum(Q(comb(2*k,k),4**k*(2*k+1))*z**(2*k+1) for k in range(10))
    return wedge>=Q(1,4)-asin/(2*pi_hi)

def run():
    queue=[(Q(0),Q(0),Q(1))]
    total=0
    while queue:
        l,r,d=queue.pop()
        assert d>=Q(1,2**17)
        if valid(l,r,d):
            total+=1
        else:
            h=d/2
            queue.extend((x,y,h) for x in (l,l+h) for y in (r,r+h) if x<=y)
    print("Rational second check",total)

if __name__=="__main__":
    assert __debug__
    run()
