"""Exact geometric constants for localize.md."""
from fractions import Fraction as Q
from math import factorial

n=16
# v_j >= a_j by the standard volume recurrence and pi>3.14.
a=[Q(1),Q(2)]
for j in range(2,n+1):a.append(2*Q(314,100)*a[j-2]/j)
for j in range(n+1):
    if a[j]*Q(9,4)**j<2**j:
        raise ArithmeticError(j)
print('Ball volume comparisons PASS, ranks 0 through 16')
# The partition cutoff is 160 times the kernel radius.
u=Q(160)
coeff=[(j+1)*((n+1)/u)**j*(1+(j+2)/u)**(n*(j+1)+1)/(1-2/u)**(n+1)
       for j in range(1,n+1)]
if not sum(coeff)<Q(3,4):raise ArithmeticError('absorption')
print('Absorption <',-((-sum(coeff)*10**9)//1),'/ 10^9 < 3/4')
if not 11*(160+18)+1<1999 or not 11*179+11+1<2000:
    raise ArithmeticError('patch range')
print('Kernel and patch radii PASS')
