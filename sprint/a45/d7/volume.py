from common import *
from itertools import product
half=Q(1,2)
ratio=Q(12,100)
def moment(n):
    def a(i):return Q(factorial(2*i),factorial(i))
    return Q(2*factorial(n),factorial(2*n+2))*sum(
        a(i)*a(j)*a(n-i-j) for i in range(n+1) for j in range(n+1-i))
coeffs=[Q(60*factorial(2*n+2)*(-1)**n, factorial(n)*factorial(n+5)) for n in range(7)]
mom=[moment(i) for i in range(7)]
def bound(q,L,z):
    V=Poly(coeffs)(z*(1/q+(X-Q(1,3))/L))
    return sum(V[i]*mom[i] for i in range(7))
def volume(s,b):
    # upper bound times sqrt(det) in units 10^-6
    a=[max(x-half,Q(0)) for x,y in b]
    c=[max(half-y,Q(0)) for x,y in b]
    e=sum(y-half for x,y in b)
    Z=max(sum(a),2*max(a),breaks[s]/2-1+2*min(a))
    M=min(ratio-(sum(a)+sum(c))/2,ratio+e/2-Z)
    if M<=0:return Q(0)
    Y=max(sum(c),Z-e)
    q=6+2*min(2*ratio,e)
    L=min(half+2*ratio,half+sum(max(half-x,y-half) for x,y in b))
    A=M-Y**2/q
    if A<=0:return Q(0)
    beta=1+2*Y/q
    return Q(98696045,10**7)*10**6/120*A**5/beta**3*bound(q,L,A/beta**2)
if __name__=='__main__':
    from triples import poly,bern_exact
    b=[(half,half)]*3
    for s in range(3):
        F=poly(s,(6,6,6))
        val=bern_exact(F,b)[0,0,0]
        print('regular',s,float(-val),float(volume(s,b))*2**.5,float(-val)-float(volume(s,b))*2**.5)
