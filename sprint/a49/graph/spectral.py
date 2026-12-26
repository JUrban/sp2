"""Recheck the Airy half-line bounds by integer polynomial identities."""
from math import comb, factorial
from intervals import asbox as R, PI
from recheck import K, mean

# g = sum c_i t^i / D, g'(0)=1, g''=(t-a/d)g to degree n-2.
n=128
a,d=23381071,10**7
D=factorial(n)*d**n
c=[0,D]
for i in range(2,n+1):
    ci,r=divmod(d*c[i-3]-a*c[i-2] if i>2 else -a*c[i-2],i*(i-1)*d)
    assert r==0
    c.append(ci)
def coefficient(i):
    return c[i] if 0<=i<=n else 0
error=0
for i in range(n+2):
    # residual d D ((t-a/d)g - g'')
    x=d*coefficient(i-1)-a*coefficient(i)-d*(i+1)*(i+2)*coefficient(i+2)
    if i<n-1:
        assert x==0
    else:
        error+=abs(x)*8**(i-1)
assert error*10**13<d*D
assert sum(i*c[i]*8**(i-1) for i in range(1,n+1))>0

# D(10^6 g(t)/t - 1) positive on [l,r] by substituting t=(l+rX)/(1+X)
# and multiplying by (1+X)^(n-1). Check every coefficient including endpoints.
for l in range(8):
    r=l+1
    v=[10**6*c[n]]
    for i in range(n-1,0,-1):
        m=len(v)
        z=10**6*c[i]-(D if i==1 else 0)
        v=[l*x+r*y+z*comb(m,k) for k,(x,y) in enumerate(zip(v+[0],[0]+v))]
    assert min(v)>0
print("Taylor comparison for 2.338107 passed")
upper=K/49+7*mean
assert upper<R("2.338108")
print("trial profile quotient",upper)
assert R("2.7600304")**3<R("2.338107")**3*PI**2/6
assert R("2.7600317")**3>R("2.338108")**3*PI**2/6
print("2.7600304 < alpha (pi^2/6)^(1/3) < 2.7600317")
