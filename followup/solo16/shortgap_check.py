"""Arithmetic for shortgap.md. Pure Python with integer and rational operations."""
import json
from pathlib import Path
from math import comb, factorial
from fractions import Fraction as Q
from even_check import need, polynomials, positive_ray, evaluate

def fourier():
    z=json.loads(Path(__file__).with_name('shortgap.json').read_text())
    need(len(z)==46 and all(type(x) is int for x in z))
    p,h=polynomials(z)
    need(h[0]>0 and p[0]>0 and evaluate(p,16)>0)
    # Multiply the shift by the common denominator 1000^45.
    q=[-sum(comb(j,i)*p[j]*23996**(j-i)*1000**(45-j+i)
            for j in range(i,46)) for i in range(46)]
    print('Positive rays for H and -P(23.996+x)',positive_ray(h),positive_ray(q))
    def atan(k,n):
        return sum(Q((-1)**i,(2*i+1)*k**(2*i+1)) for i in range(n))
    low=Q(31415926,10**7)
    need(16*atan(5,6)-4*atan(239,3)>low)
    E=sum(Q(8**i,factorial(i)) for i in range(46))
    bound=(h[0]*(low/2)**8/16-p[0])*E/evaluate(p,16)
    need(bound>4286 and 16*4286>15*4440)
    print('Contact lower bound >',int(bound*10**5),'/ 10^5')

delta=Q(1,8000)
eps=Q(1,1000)
n=2144
top=2220
budget=53400
Z=Q(126,5)
c,p,q=Q(5,768),Q(15,16),Q(3,64)
b2,b4=Q(57,256),Q(17,24)
a2,a4=Q(255,11264),Q(85,384)
R=max(b2/a2,b4/a4)
aq=Q(1,10**6)
ad=Q(3,16000000)
alpha,beta=Q(243,1190),Q(1188,35)
eta=Q(1,1000)
def estimates():
    # Crude products for deviations <=delta from one, in unnormalized dots.
    need((1+delta)**2*(2+delta)*delta/256 <= aq)
    need((1+delta)**2*(2+delta)*delta*(4-(1-delta)**2)/4096<=ad)
    bound=(1+eps)**2*(2+eps)*eps*(4-(1-eps)**2)/4096
    need(max(bound,eps**2/1024)<=Q(3,2000000))
    u=(1+delta)/(5+delta)
    need(0<Q(1,15)-u*u and (1-u*u)/(Q(1,15)-u*u)<37)
    need(Q(top*(top-2160),3072)>Q(2*65536,4096)+ad*top**2)
    need(Q(1,3072)>ad)
    def lower(l,f):
        z=Q(n*(2160-n),3072)+Q(f,4096)+ad*top**2
        e2=(c*l*l-p*l+R*z+Q(f,1024)+aq*top**2)/q
        e1=(l*l-16*l-4*e2-f)/(1+delta)**2
        return 1+l+Q(f,2)+e1/72+(l*(l-1)-e2-e1-f)/240
    A=lower(n,0)
    B=(lower(n+2,0)-2*lower(n+1,0)+A)/2
    need(A>39000 and B>0 and lower(n+1,0)-A>B and lower(n,1)>A)
    need(lower(n,budget)>65536)
    need(Q(n*(2160-n),3072)+Q(budget,4096)+ad*top**2<Z)
    print('Class count >',int(A),'ordered fractional pairs <',budget,'energy <',Z)

def degrees():
    # The constant coefficient of J vanishes.
    s=delta/3
    err=Q(189,10)*(17*s**3+3*s)/14+Q(1296,85)*(323*s**4+102*s**2)/224
    need(err<eta)
    def K(m):return min(m-1,(m+beta)/(2-alpha-eta))
    for m,t in ((1,51),(27,186),(95,211)):
        variance=min(b2**2/a2+b4**2/a4,R*((p+q*K(m))/m+aq-c))
        h=n*c-p-q*t-aq*top
        need(h>0 and h*h>Z*variance)
        print('At size',m,'mean degree >',t)
    need(1+Q(51,2)>26 and 1+Q(186,2)>=94)
    need(95+Q(211,2)-K(95)>128)
    need(n-(budget-1)//129>=1730)
    need(108*eps<1 and (7+16)<4*Q(5999,1000))
    print('At least 1730 lines with all errors <=',eps)

def frame():
    g=1730
    z=Q(g*(2160-g),3072)+Q(3*g*g,2000000)
    need((Q(g,16)-7)**2>Q(15,16)*z/a2)
    need(g<7*16**2)
    ks=[0,1]
    for j in range(2,16):
        d0=Q(15,j*(j+2)*(j+4))-Q(15,16*j*(j+2))+Q(1,64*j)
        d2=Q(45,(j+4)*(j+6))-Q(30,16*(j+4))+Q(1,64)
        d4=Q(15,j+8)-Q(5,16)
        need(d2>=0 and d4>=0 and d0>Q(3,2000000))
        ks.append(int(Q(45,64)/(d0-Q(3,2000000))))
    print('Subspace upper bounds',ks)
    prod=1
    for k in ks:prod*=g-k
    need(factorial(16)*Q(g,4)**16<(52*15)**2*prod)
    need(52*16*eps<1 and 52*delta<1)
    print('Index < 52 and diagonal rounding PASS')
    # Lower bound on the variance of a traceless quadratic.
    var=Q(15,16)*Z/a2
    h=Q(n,144)-var/n
    need(h>0 and h*h>Z*(Q(15,16*25)/a2+Q(17,24)/a4))
    print('Perfection inequality PASS')

if __name__=='__main__':
    fourier()
    estimates()
    degrees()
    frame()
