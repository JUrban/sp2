"""Fractions in the uniform binary depth bound. Python 3 standard library."""
from fractions import Fraction as F
from math import comb

def cost(t,n):
    r=2**(n-1)
    return sum(comb(16-t,j-t)*r**t*(r-1)**(j-t) * F(1,2**j)*(F(1,2**j)-F(1,32))
               for j in range(t,5))/2**(8*n)

def compare(n):
    v=[cost(t,n) for t in range(5)]
    assert all(v[i]>v[i+1] for i in range(4))
    a=v[0]+17*v[1]+270*v[2]
    b=2*(2*v[1]+286*v[2])
    c=F(5,128)
    print("depth",n)
    print("weights",*(str(x) for x in v))
    for label,err,q in [('even',a,F(53,1000)),('odd',b,F(3,50))]:
        print(label,"error",err,"test at",q,"slack",q*(q-c)-err)
        assert err<q*(q-c)

if __name__=="__main__":
    compare(3)
    for j in range(5):
        assert F(7,3)**j<256
    for n in range(4,17):
        assert all(cost(t,n)<cost(t,n-1)for t in range(5))
