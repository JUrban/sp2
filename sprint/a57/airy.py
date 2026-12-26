"""Rational check of a one-dimensional Airy eigenvalue enclosure."""
from fractions import Fraction as Q
from math import comb
from check import K0,T0,R
def bernstein(P,a,b):
    # Coefficients on [a,b] from the power basis on [0,1].
    n=len(P)-1
    d=[sum(P[i]*comb(i,k)*a**(i-k) for i in range(k,n+1))*(b-a)**k for k in range(n+1)]
    return [sum(d[k]*Q(comb(i,k),comb(n,k)) for k in range(i+1)) for i in range(n+1)]

def bound():
    A=Q("2.3381071")
    low=Q("2.338107")
    n=128
    c=[Q(0),Q(1)]
    for k in range(n-1):
        c.append(((c[k-1] if k else 0)-A*c[k])/((k+1)*(k+2)))
    T=8
    for a,b in [(0,4),(4,6),(6,7),(7,T)]:
        m=min(bernstein(c[1:],a,b))
        print("lower bound for g/t",a,b,float(m))
        assert m>Q("0.000001")
    tail=abs(c[n-2]-A*c[n-1])*T**(n-2)+abs(c[n-1]-A*c[n])*T**(n-1)+abs(c[n])*T**n
    print("error",float(tail))
    assert tail<(A-low)*Q("0.000001")
    derivative=sum(i*c[i]*T**(i-1) for i in range(1,n+1))
    print("derivative",float(derivative))
    assert derivative>0
    upper=K0/49+7*T0
    assert upper<R("2.338108")
    print("upper",upper)
    S=(R.pi()**2/6).root(3)
    print("limiting interval",R("2.338107")*S,R("2.338108")*S)
if __name__=="__main__":bound()
