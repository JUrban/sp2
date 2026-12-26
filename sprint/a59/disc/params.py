"""Directed constants for the polynomial window audit."""
from flint import arb as Q, acb as C, ctx
ctx.prec=144
ctx.threads=1
if not __debug__: raise RuntimeError("Enable assertions")
pi=Q.pi()
T,p=pi/2,2/pi
chi=pi*pi/12
L=Q(13)/8
e=Q(1)/500
r=Q(1)/2
lam=Q(7)/400
gamma=Q("0.00231")
Y=Q(9)/2
H=(pi*Q("2.13855")).cosh()
c=Q(".3124486")
poles=[tuple(map(Q,row)) for row in [
    (".042",".000111"),(".0985",".000961"),(".2481",".01618"),(".4699",".000767")]]
b=pi*c*(1+4*sum(d for _,d in poles))/(2*H*H)
rho=b.sqrt()
m0=2*10**9
m1=225*10**7
M0=m0*rho**3
M1=m1*rho**3
norm=Q("2.58")*(m1*b).sqrt()/pi
k=chi*L*L/2
f0=k*e/2+rho/Q("1.96")
coeff=[1000,1849,-3378,4062,-4637,1604]
def P(d): return sum(a*d**j for j,a in enumerate(coeff))/1000
def P1(d): return sum(a*j*d**(j-1) for j,a in enumerate(coeff) if j)/1000
def cells(lo,hi,n):
    step=(hi-lo)/n
    for j in range(n):
        yield (lo+j*step).union(lo+(j+1)*step)
