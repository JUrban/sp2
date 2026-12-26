"""Audit projected angles, LP bounds, multiplicities and integral estimates."""
from core import *

def t(x):
    return Q(x,1000)

def poly(n,c):
    assert min(c)>=0 and c[0]>0
    return sum(k*harmonic(n,l) for l,k in enumerate(c))/10**7

edge,umax,vmax,wmax = map(t,[460,505,373,318])
coeffs = ([7396056,27705683,47977666,53109980,36399579,15944290,0,0,0,2616409],
          [9742118,26973722,27820620,13814712],
          [9452310,20598443,12315548,0,0,1180585])
fs = [poly(5-j,c) for j,c in enumerate(coeffs)]
ideal = [X,(4*X-1)/3,(3*X-1)/2]
y = [f(s) for f,s in zip(fs,ideal)]

def projections():
    q,r = edge,umax
    assert q>r*r and (r-q*q)/(1-q*q)<vmax
    m2 = 2*q*q/(1+r)
    v2 = (r-q)**2/(2-2*r)
    assert (r+v2)**2 < t(960)**2*m2
    assert t(960)**2 < 1-v2
    assert (r+v2)**2 < m2*(1-v2)**2
    assert (r+v2-m2)/(1-v2-m2)<wmax
    assert q*q-t(40)>0 and r<(1-r*r)**2
    zlo,zhi = t(250),t(395)
    assert (q-r*r)/(1-q*q)>zlo and (r-q*q)/(1-r*r)<zhi
    s2 = 1-2*r*r/(1+q)-v2
    assert s2 > t(648)
    # Bound z'/rr' - t*z/r^2 and the derivative in the anchor variable.
    assert zlo>wmax*zhi/s2 and zhi*(1+t(170))<s2
    assert (2+2*wmax)*zhi**2 < s2
    for n,w,c,size in [(4,vmax,[9990000,35471412,56227373,48877187,19948839,0,0,4248919,2421305],18),
                       (3,wmax,[9990000,28849150,29192077,20553658,0,0,0,4391067],10)]:
        nonnegative(-poly(n,c),-1,w)
        assert sum(c) < size*c[0]
    for j,f in enumerate(fs):
        a,b = ideal[j](t(220)),ideal[j](Q(1,2))
        end = [umax,vmax,wmax][j]
        assert a==[t(220),t(-40),t(-170)][j]
        assert ideal[j](umax)<=end
        nonnegative(-f,-1,a)
        nonnegative(1-f,a,b)
        nonnegative(-y[j],-1,t(220))
        nonnegative(f.derivative(),a,end)
        nonnegative([11,6,4][j]-f.derivative(),a,end)
    print('Projections and harmonic bounds passed.')

def integral():
    a = Q(1,32)
    inverse_norm = Q(14,5)
    assert inverse_norm*a/2/(1-inverse_norm*a) < t(50)
    l,h = t(350),t(450)
    assert l>2*h**2*Q(3,4) and h>2*h**2
    d = t(90)
    assert d-h*a>0 and Q(9,2)*h/d < 32
    # Uniform simplex moment upper bound after inverse comparison.
    qavg = (8/l**2 + 2*(1/l-1/h)**2)/(20*(1-2*a))
    assert qavg<t(3600)
    z = 2/(1+(arb(1)+d*qavg).sqrt())
    assert z>arb(t(929))
    det = Q(5,16)/(1-t(800)*a)
    m = t(400)*(4+2*h*a)/4
    beta = 1/prod(Q(i,2) for i in [3,5,7,9])
    floor = 2*d**4*arb(d).sqrt()*z**4*beta/(16*arb(det).sqrt()*m**4)
    assert det<t(570)**2 and floor>arb(Q(2,10**6))
    print('Integral lower prefactor',floor)

def accounting():
    c,d,e = [Q(w[0],10**7) for w in coeffs]
    h,k,l = [f(1) for f in fs]
    v,w = t(14170),t(5970)
    b = 2*e*w-l
    a = (2*d*v-k)*b-e*w*w
    assert 0<a<104 and 0<b<7
    base = 45*(a*(45*c-h)-b*d*v**2)
    assert base>4800
    n,m = 17,9
    # Underlying unordered pair of test points, two orders, ordered anchors.
    h0,h1,h2 = 2*a,2*m*b,2*m*(m-1)
    assert h0<208 and h1<126 and h2==144
    excess = 11*h0+8*h1+6*h2+4*h2
    gap = 6*2*2*(n-1)*b+4*5*h2
    assert excess<4800 and gap<5600
    assert Q(2*6,7)>radius**2
    unit = Q(4,5)*Q(2,10**6)
    per = unit/factorial(4)
    assert 4800*per==t(320)/1000
    gap_cost = 5600*per + 32*unit*comb(m,2)
    excess_cost = (4800*per+t(120)/45)*n/4+32*unit*Q(n*m*(m-1),6)
    assert gap_cost<Q(225,100000) and excess_cost<t(30)
    print('Clique base',float(base),'gap cost',float(gap_cost),'radial cost',float(excess_cost))

if __name__=='__main__':
    projections()
    integral()
    accounting()
