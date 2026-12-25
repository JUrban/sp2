"""Upper envelopes valid for every n >= 4096 in the degree range of tail.md."""
from verify import arb,ctx,moments

ctx.prec=128
one=arb(1)
N=4095
lo,hi=arb('0.35'),arb('0.49')
D=arb('3.95')
h=16*one/N
E=h.exp()
# Bounds for the quadratic defining xi, normalized by n^2.
assert 4*arb('.05')*(arb('1.05')-one/4096)>arb('.209')
assert 4*arb('.07')*arb('1.07')+2*one/4096<arb('.301')
assert arb('.209')-arb('.001')*arb('.4')-arb('1.3')*arb('.4')**2>0
# At .49 use the common term 4 lambda(1-t^2), not independent extremes.
assert arb('.2996')*(1-hi**2)+2*one/4096-(1-2*one/4096)*hi**2<0
assert 27*arb.pi()**2/(arb('.4')*4096**2)<arb('.05')**3
assert 27*arb.pi()**2*(2*arb('1.3')*hi+arb('.001'))**2<12**3*(1-hi**2)**4
assert (1-hi)*(-D/N).exp()>one/2
assert 128*h.cosh()/N<(1-hi)*(16-D)
assert lo>(1-lo)*h*E and hi+(1-lo)*D/N<1
assert (1+3*hi)/(1+hi)*D<32
Q=one/4000
q=one/2400
z=arb('.0027')
assert h.cosh()/(2*(1-hi)*N)<Q and Q*16<1
assert (1+3*hi)/(1+hi)/N*E**2<q
assert (1+hi**2)/(2*(1-hi**2)**2)<arb('1.1')
assert (arb('1.5')/256+arb('1.1')/4096)*((1-lo)*4096/N)**2*E**3<z

m=moments(arb(16))
def cube(v,u):
    return u[3]-3*v*u[2]+3*v*v*u[1]-v*v*v*u[0]
for v in [arb(0),D]:
    absolute=cube(v,m)-2*cube(v,moments(v))
    square=m[2]-2*v*m[1]+v*v*m[0]+2*D*Q*m[2]/5+3*Q*Q*m[4]/35
    bound=v*m[0]-m[1]+Q*m[2]/5+q*square+z*absolute
    print('v',v,'integral upper',bound)
    assert bound<0
ratio=2*(-D/2).exp()
assert ratio<arb('0.278')
print('PASS n >= 4096, n/20 <= k <= 7n/100, ratio <',ratio)
