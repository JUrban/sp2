from common import *

def positive(f,depth=35):
    # Bernstein on the unit interval
    n=f.degree()
    v=[f[j]/comb(n,j) for j in range(n+1)]
    b=[sum(v[j]*comb(i,j) for j in range(i+1)) for i in range(n+1)]
    def rec(b,k):
        if min(b)>=0:return
        assert k>0 and b[0]>=0 and b[-1]>=0,(k,float(b[0]),float(b[-1]))
        left=[];right=[]
        while b:
            left.append(b[0]);right.append(b[-1])
            b=[(u+v)/2 for u,v in zip(b,b[1:])]
        rec(left,k-1)
        rec(right[::-1],k-1)
    rec(b,depth)

def charge(j,c,allowed):
    lo,hi=breaks[j:j+2]
    d=lo+(hi-lo)*X
    t=7*d*d/4
    pi=Q(3141592653589793239,10**18)
    R=Q(1272792206135785544,10**18)
    assert arb.pi()<pi and R*R>R2
    h=d/2
    S=pi**3/6*(16*R**7/35-R2**3*h+R2**2*h**3-3*R2*h**5/5+h**7/7)
    a=sum(x*f for x,f in zip(c,ph[j]))-Ds[j]
    b=a(d)-S+allowed/10**6
    m=t(1)
    k=70
    assert m<k+2
    tail=sum(abs(v) for v in b.coeffs())*m**(k+1)/factorial(k+1)/(1-m/(k+2))
    E=Poly([Q(1,factorial(i)) for i in range(k+1)])(t)
    positive(b*E-p(t)-tail)
def minimum(v,r,B):
    return 10**6*(r-dot(v,B.inv()))/6
def floors():
    m=Ms[0]
    spot=Mat([[m[i,j] for j in range(7)] for i in range(7)])
    v=[m[i,7] for i in range(7)]
    gains=[minimum(a[:-1],a[-1],b[0]) for a,b in zip(ad,Bs)]
    gains[0]+=minimum(v,m[7,7],spot)
    print('angular per anchor',list(map(float,gains)))
    floors=[Q(i,1000) for i in [116,118,14]]
    assert min(u-v for u,v in zip(gains,floors))>0
    return floors
def check():
    weights=floors()
    slope=Q(91,10)
    c=[Q(i,10**14) for i in [-953260357, -5004172, -948390, -15311129, -792961186, 203518136, 40619811, -31884196, -159514261, 154013326, -12067328, 7384652, -6614351, -5572115]]
    for j in range(4):
        charge(j,c,sum(weights[j:],Q(0))+(slope if j<3 else 0))
    C=10**6*(theta-dot([a-b for a,b in zip(z,c)],As[0].inv())/2)
    print('radial intercept',float(C))
    gain=min(C-k*slope+Q(comb(k,3),1000) for k in range(415))
    print('minimum',float(gain))
    assert gain>440
if __name__=='__main__':check()
