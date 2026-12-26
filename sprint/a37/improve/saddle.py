"""Directed inequalities for the finite Bromwich saddle."""
from pos import A
N=A('1.999999')*10**12
pi=A.pi()
assert 430**2<N
assert A('.85')/A('.15')>6-A('.5')
assert (1-152*100/N.sqrt())**-3<A('1.04')
assert (1+151**2)<152**2
assert 5000*100/(6*N.sqrt())<A('.1')
assert 5000*10**3/(6*N.sqrt())<1
assert 100*A('.04').sqrt()>10
z=5000/(6*N.sqrt())
assert (-A('.5')-z).exp()*z.cos()>A('.6')
assert (-A(40)).exp()/4<A('.001')
assert A(500).sqrt()*(-A(25)).exp()/A('.25')<A('.001')
assert 2*A(500).sqrt()*N.sqrt()*2**(-N*A('.005'))/(N*A('.005')-1)<A('.001')
assert A('1.19')/(2*pi*A(500).sqrt())>A('.008')
assert A('.008')*(2*pi).sqrt()/A(2).exp()>A('.001')
a=A('.999999')
assert (1-a*a).rsqrt()*(1/(6*10**12*(1-a))).exp()<1000
assert (10**12*A(10**12)**5).log()<A('1e-7')*10**12
assert 4*2*10**6 < 60**4
print("Saddle and prefactors pass")
