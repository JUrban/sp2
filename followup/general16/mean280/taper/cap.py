"""Coefficient proof of a projected cap for squared radii through 4.15."""
from fractions import Fraction as Q
from math import comb

def slack(s,j):
    z=s+Q(3,80)*(1-s)
    if j==2:
        return Q(1,14)-s-(z-s)*(z+1)
    if j==3:
        p=1+s
        q=1+14*s
        return (2*p*q-s*q*q)/14-s*p*p-(z-s)*(q*z+p)**2
    if j==4:
        q=16*s
        return ((Q(3,16)-s)*q*q+2*q*(1-s)+(1-14*s))/14-(z+1)*(z-s)*(q*z+1)**2
    raise ValueError

def proof(j,l,r,d):
    # Recover the power coefficients by inverting Vandermonde at i/d.
    v=[Q(i,d) for i in range(d+1)]
    L=[[t**k for k in range(d+1)]+[slack(l+t*(r-l),j)] for t in v]
    for i in range(d+1):
        L[i]=[x/L[i][i] for x in L[i]]
        for k in range(d+1):
            if k!=i:
                L[k]=[x-L[k][i]*y for x,y in zip(L[k],L[i])]
    a=[w[-1] for w in L]
    b=[sum(a[k]*comb(i,k)/comb(d,k) for k in range(i+1)) for i in range(d+1)]
    print(j,l,r,d,*b)
    assert min(b)>0
    return b
if __name__=="__main__":
    if not __debug__:raise SystemExit("Enable assertions")
    proof(2,-Q(1,14),Q(0),2)
    proof(3,Q(0),Q(1,5),5)
    proof(4,Q(1,5),Q(43,169),6)
