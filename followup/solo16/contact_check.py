"""Exact integer and rational checks for lattice-gaps.md. Standard library only."""
import json
from pathlib import Path
from math import comb,factorial
from fractions import Fraction as Q
from even_check import need, polynomials, positive_ray, evaluate

def check(w):
    s,z=w['s'],w['z']
    need(s==4 and w['tail']==6 and len(z)==46 and all(type(x) is int for x in z))
    p,h=polynomials(z)
    d=len(z)-1
    need(h[0]>0 and evaluate(p,4*s)>0)
    q=[-sum(comb(j,i)*p[j]*(6*s)**(j-i) for j in range(i,d+1)) for i in range(d+1)]
    print('H nonnegative from 0, leaves and depth',positive_ray(h))
    print('-P nonnegative from 24, leaves and depth',positive_ray(q))
    def atan(k,n):
        return sum(Q((-1)**i,(2*i+1)*k**(2*i+1)) for i in range(n))
    low=Q(31415926,10**7)
    need(16*atan(5,6)-4*atan(239,3)>low)
    E=sum(Q((2*s)**i,factorial(i)) for i in range(d+1))
    bound=(h[0]*(2*low/s)**8/16-p[0])*E/evaluate(p,4*s)
    need(bound>4287)
    print('Mean contact count greater than',int(bound*10**5),'/ 10^5')
    for u,t,M in [(Q(9,128),Q(1,8),816),(Q(1,24),Q(1,6),286)]:
        n=4288
        c0=Q(1,96)-u/16
        c2=(Q(3,10)-u)*Q(15,16)
        c4=Q(17,24)
        gap=c0-t*(t-u)*Q(2*M,n)
        var=(c2*c2/Q(255,11264)+c4*c4/Q(85,384))*Q(4320-n,3072*n)
        need(gap>0 and gap**2>var)
        print('Moment obstruction PASS at',u,'gap',gap)
    # P_j^n in the normalization P_j^n(1)=1.
    def g(n,t):
        vals=[1,t]
        for j in range(1,6):
            vals.append(((2*j+n-2)*t*vals[-1]-j*vals[-2])/(j+n-2))
        return vals
    for i in range(7):
        x=Q(i,6)
        P=g(16,x)
        need(x**2*(x**2-Q(1,16))*(x**2-Q(1,4)) ==
             Q(1,3072)+Q(255,11264)*P[2]+Q(85,384)*P[4]+Q(323,704)*P[6])
        need(x*x==Q(1,16)+Q(15,16)*P[2])
        need(x**4==Q(3,10)*x*x-Q(1,120)+Q(17,24)*P[4])
        P=g(15,x)
        need(17*(5*x-2)*(5*x+1)*(10*x-1)*(495*x+191)/6594 ==
             1+Q(373150,8949)*P[2]+Q(10625,471)*P[3]+Q(660000,2983)*P[4])
    need(Q(44982,157)<287 and comb(18,3)==816)
    print('Gegenbauer identities PASS by interpolation')

if __name__=='__main__':
    check(json.loads(Path(__file__).with_name('contact.json').read_text()))
