"""Audit the D6 four-cap argument, including a sharper radial comparison."""
from core import *

def poly(n,c):
    assert min(c)>=0 and c[0]>0
    return sum(k*harmonic(n,l) for l,k in enumerate(c))/10**7

edge,umax,vmax,wmax = map(c,[48,51,37,30])
coeffs = ([5262633,22417716,43959261,54306643,40803700,19763924,0,0,0,3884012],
          [9842617,31405126,41745947,28904397,8717960],
          [11076939,27956110,25038197,8271621])
fs = ([5353722,22937864,45263417,56408148,42741572,20968209,0,0,0,4266099],
          [10117216,32649034,44017632,31087176,9598363],
          [11378753,29177166,26732831,9110113])
fs = [poly(6-j,d) for j,d in enumerate(coeffs)]
ideal = [X,(4*X-1)/3,(3*X-1)/2]
y = [f(s) for f,s in zip(fs,ideal)]

def projections():
    q,r = edge,umax
    assert q>r*r and (r-q*q)/(1-q*q)<vmax
    m2 = 2*q*q/(1+r)
    v2 = (r-q)**2/(2-2*r)
    assert (r+v2)**2 < c(94)**2*m2
    assert c(94)**2 < 1-v2
    assert (r+v2)**2 < m2*(1-v2)**2
    assert (r+v2-m2)/(1-v2-m2)<wmax
    assert q*q-Q(1,15)>0 and r<(1-r*r)**2
    zlo,zhi = c(28),c(38)
    assert (q-r*r)/(1-q*q)>zlo and (r-q*q)/(1-r*r)<zhi
    s2 = 1-2*r*r/(1+q)-v2
    assert s2 > Q(647,1000)
    assert zlo>wmax*zhi/s2 and zhi*(1+c(20)/s2)<s2
    assert (2+2*wmax)*zhi**2 < s2
    for n,w,co,size in [(5,vmax,[9990000,47388645,89713779,92912398,44808650,0,0,4225034],29),
                       (4,wmax,[9990000,34647851,48713533,39058130,8695572,0,0,5660110],15)]:
        nonnegative(-poly(n,co),-1,w)
        assert sum(co) < size*co[0]
    for j,f in enumerate(fs):
        a,b = ideal[j](c(20)),ideal[j](Q(1,2))
        end = [umax,vmax,wmax][j]
        assert a==[c(20),Q(-1,15),c(-20)][j]
        assert ideal[j](umax)<=end
        nonnegative(-f,-1,a)
        nonnegative(1-f,a,b)
        nonnegative(f.derivative(),a,end)
        nonnegative([10,7,5][j]-f.derivative(),a,end)
    print('D6 projection bounds passed.')

v,h = Q(1673,10**4),Q(1672,10**4)
v_star,h_star = Q(167365,10**6),Q(16736,10**5)

def integral():
    a = Q(1,36)
    assert c(140)/(1-c(280)*a)<c(152)
    lo,hi = Q(357,1000),Q(443,1000)
    assert c(40)-c(152)*a>lo and c(40)+c(152)*a<hi
    assert lo>2*hi**2*Q(3,4) and hi>2*hi**2
    assert c(152)/(c(40)*lo)<c(1066) and c(152)/c(40)**2==c(950)
    m = c(250)+c(1066)*X
    var = (c(1008)*X)**2
    nonnegative(20*(1-2*X)*(c(250)+31*X)-8*(m*m+var),Q(0),a)
    # Integrate the complete radial factor at complementary dimension two.
    f = X**4*(1+2*(1-X)/3)
    nonnegative(f.derivative(),Q(0),Q(1))
    nonnegative(f.derivative().derivative(),Q(0),Q(1))
    z = Q(9597,10**4)
    d = c(7)
    assert z*z*(1+d*c(250))<(2-z)**2
    assert z>d*31*a/4
    det = Q(5591,10**4)
    assert det**2>Q(5,16)
    slope = c(40)+2*hi+5*hi/d+d*31/z
    assert slope<36
    prefactor = 10**6*arb.pi()*d**5*f(z)/(1920*det*c(40)**4)
    assert prefactor>arb(v_star) and v_star>v
    # Five-cap upper bound via the simplex times a segment.
    eig = c(50)-4*(c(50)-edge)
    delta = R2-Q(5,3)
    lmin = 2-R2
    fifth = 10**6*2*arb(delta).sqrt()*delta**5/(2**5*120*lmin**5*arb(eig**5).sqrt())
    assert fifth<arb(Q(1,10**6))
    assert h<=v-Q(12,5)*Q(1,10**6)
    assert h_star<=v_star-Q(12,5)*Q(1,10**6)
    print('four-cap constant',prefactor,'loss coefficient',float(slope),'five-cap upper',fifth)

def accounting(v,h,integer=False):
    c0,c1,c2 = [Q(a[0],10**7) for a in coeffs]
    h0,h1,h2 = [f(1) for f in fs]
    if integer:
        s1,s2 = 45,21
        t1,t2 = 22*23,10*11
        extra = Q(232,10000)
        w = c(576),c(324),c(254)
    else:
        z1,z2 = c(2256),c(1015)
        s1,s2 = 2*z1,2*z2
        t1,t2 = z1**2,z2**2
        extra = Q(23,1000)
        w = c(555),c(310),c(254)
    b2 = c2*s2-h2
    b1 = c1*s1-h1
    B = b1*b2-c2*t2
    assert min(B,b1,b2)>0
    base = 79*(B*(79*c0-h0)-b2*c1*t1)
    triangles = 79*(b1*(79*c0-h0)-c1*t1)
    assert base*h/24>c(49870) and triangles*extra/6>69
    if integer:
        assert base*h/24>c(50283) and triangles*extra/6>c(6972)
    print('clique gains',float(base*h/24),float(triangles*extra/6))
    n,m = 28,14
    H0,H1,H2 = 2*(B*h/24+b1*extra/6),2*m*(b2*h/24+extra/6),2*m*(m-1)*h/24
    assert all(r<=s for r,s in zip((H0,H1,H2),w))
    excess = 10*H0+10*H1+13*H2
    gap = 7*2*2*(n-1)*(b2*h/24+extra/6)+5*5*H2
    gapcost = gap + 36*v*comb(m,2)
    radial = excess*n/4 + 36*v*850
    assert gapcost<700 and radial<6000
    for u,p in [(25,c(60)),(26,c(90)),(30,2),(48,10)]:
        val = sum(a*max(Q(0),f(c(u))) for a,f in zip(w,y))
        assert val<p
    assert Q(12,7)>R2
    print('K3/6',float(triangles/6),'H coefficients',*(float(i) for i in [H0,H1,H2]))
    print('clique base',float(base),'gap cost',float(gapcost),'radial cost',float(radial))

def check():
    projections()
    integral()
    accounting(v,h)
    accounting(v_star,h_star,True)

if __name__=='__main__':
    check()
