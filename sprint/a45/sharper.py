"""Independent arithmetic for a44's sharper regular and clique comparisons."""
from angular import *
from clique import coefs,fs,ys,q,nonneg
from math import factorial

def regular():
    # U(z(c)) and the numerators of its signed derivatives in c
    h=1-X
    U=X**3*(1+9*h/11+18*h**2/143-2*h**3/143+9*h**4/2431)
    p=U
    for n in range(8):
        nonneg(p,Q(0),Q(1))
        p=X**3*((2-X)*p.derivative()+2*n*p)
    # Moments of t = sum x_i^2 on the 2-simplex
    def moment(n):
        def a(k):return Q(factorial(2*k),factorial(k))
        return Q(2*factorial(n),factorial(2*n+2))*sum(
            a(i)*a(j)*a(n-i-j) for i in range(n+1) for j in range(n+1-i))
    t=[Q(1,3),Q(4,9),Q(2,3),Q(8,9)]
    M=Mat([[v**j for j in range(7)] for v in t]+
          [[Q(0)]+[j*v**(j-1) for j in range(1,7)] for v in t[1:]])
    weights=(Mat([[moment(n) for n in range(7)]])*M.inv()).entries()
    def evalpoly(f,x):
        return sum(f[j]*x**j for j in range(f.degree()+1))
    d=arb(17)/100
    z=[2/(1+(1+d*(8*v-2)).sqrt()) for v in t]
    rhs=[evalpoly(U,x) for x in z]+[
        evalpoly(U.derivative(),x)*(-x**3/(4*(2-x)))*8*d for x in z[1:]]
    pre=10**6*4*arb.pi()/945*d**4*d.sqrt()*8*arb(2).sqrt()
    bound=pre*sum(w*x for w,x in zip(weights,rhs))
    assert pre<52 and bound<Q(44025,1000)
    Y=bern_exact(li(),[(q(48),q(51))]*3)
    der=max(abs(z) for z in np.diff(Y,axis=0).ravel())*12*Q(100,3)
    assert der<119
    print('Hermite regular, derivative',bound,float(der))

def count():
    c0,c1,c2=[Q(c[0],10**7) for c in coefs]
    h0,h1,h2=[f(1) for f in fs]
    z1,z2=q(2256),q(1015)
    b1,b2=2*c1*z1-h1,2*c2*z2-h2
    B=b1*b2-c2*z2**2
    K=B*79*(79*c0-h0)-b2*79*c1*z1**2
    L=b1*79*(79*c0-h0)-79*c1*z1**2
    a,b,v=Q(1672,240000),Q(23,6000),Q(1673,10000)
    assert a*K>Q(4987,10) and b*L>69 and min(B,b1,b2)>0
    d0,d1,d2=2*(a*B+b*b1),28*(a*b2+b),364*a
    assert 7*(10*d0+10*d1+13*d2)+36*v*850<6000
    assert 756*(a*b2+b)+25*d2+36*v*91<700
    for u,p in [(25,q(60)),(26,q(90)),(30,2),(48,10)]:
        assert sum(d*max(Q(0),f(q(u))) for d,f in zip([d0,d1,d2],ys))<=p
    print('four and three cliques',float(a*K),float(b*L))

if __name__=='__main__':
    regular()
    count()
