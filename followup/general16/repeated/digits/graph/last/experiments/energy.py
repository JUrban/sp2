"""Numerical tests for a partition at a circle cut and Parseval."""
import reverse
from reverse import charge
from math import sqrt


def energy(h,D,H):
    if h>192/sqrt(D):return 0,None
    C=256/sqrt(D)
    a=max(min(H.get(D*k*k,C/k)/h,1.) for k in range(2,65))
    if a>=1-1.e-10:return 1e5,a
    f=4.5 if a<=2/3 else 1/(a*(1-a))
    return (2+sqrt(max(0,C/h-1)*f))**2/h,round(a,4)


if __name__=="__main__":
    import sys
    old=reverse.bound
    reverse.bound=lambda *x:min([old(*x),energy(*x)],key=lambda p:p[0])
    reverse.run(*map(float,sys.argv[1:]))
