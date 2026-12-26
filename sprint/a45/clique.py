
"""Spherical and integral estimates for four near caps."""
from common import *
def poly(n,c):
    assert min(c)>=0 and c[0]>0
    return sum(Q(w,10**7)*p for p,w in zip(ultras(n,len(c)-1),c))
def nonneg(f,a,b,k=32):
    if min(bernpolys([f],a,b,f.degree()).entries())>=0:return
    assert k>0,(a,b,float(f(a)))
    m=(a+b)/2
    nonneg(f,a,m,k-1)
    nonneg(f,m,b,k-1)

coefs=[[5262633,22417716,43959261,54306643,40803700,19763924,0,0,0,3884012],
       [9842617,31405126,41745947,28904397,8717960],
       [11076939,27956110,25038197,8271621]]
fs=[poly(6-j,c) for j,c in enumerate(coefs)]
ys=[f((2*(j+1)*X-j)/(j+2)) for j,f in enumerate(fs)]
q=lambda p:Q(p,100)
def check():
    for dim,cap,c,N in [
            (5,q(37),[9990000,47388645,89713779,92912398,44808650,0,0,4225034],29),
            (4,q(30),[9990000,34647851,48713533,39058130,8695572,0,0,5660110],15)]:
        assert sum(c)<N*c[0]
        nonneg(-poly(dim,c),Q(-1),cap)
    for j,f in enumerate(fs):
        a,b,c=[q(20),-Q(1,15),-q(20)][j],Q(1,j+2),[q(51),q(37),q(30)][j]
        nonneg(-f,Q(-1),a)
        nonneg(1-f,a,b)
        nonneg([10,7,5][j]-f.derivative(),a,c)
        nonneg(f.derivative(),a,c)
    c0,c1,c2=[Q(c[0],10**7) for c in coefs]
    h0,h1,h2=[f(1) for f in fs]
    z1,z2=q(2256),q(1015)
    b1,b2=2*c1*z1-h1,2*c2*z2-h2
    B=b1*b2-c2*z2**2
    K=B*79*(79*c0-h0)-b2*79*c1*z1**2
    print('K4',float(K),float(B),float(b2),'gain',float(K*Q(1672,10000)/24))
    assert 0<B<=390 and b1>=0 and 0<b2<=16

    h=Q(1672,10000)
    v=Q(1673,10000)
    assert K*h/24>490
    for m,c in [(780,q(544)),(448,q(313)),(364,q(254))]:
        assert m*h/24<=c
    excess=(390*20+16*280+4732)*h/24
    gap=(16*756+9100)*h/24+36*v*91
    assert excess*7+36*v*850<6000
    assert gap<700
    for u,p in [(25,q(60)),(26,q(90)),(30,2),(48,10)]:
        assert sum(a*max(Q(0),f(q(u))) for a,f in zip([q(544),q(313),q(254)],ys))<=p
    # Checks for projection parameters
    m2=q(48)**2*2/q(151)
    v2=q(3)**2/q(98)
    assert (q(51)-q(48)**2)/(1-q(48)**2)<q(37)
    assert (q(51)+v2-m2)/(1-m2-v2)<q(30)
    assert (q(51)+v2)**2 < m2*(1-v2)**2
    assert 1-q(102)**2/(2*q(148))-v2>Q(647,1000)
    assert q(51)/(1-q(51)**2)**2<1 and q(48)**2>Q(1,15)
    assert (q(48)-q(51)**2)/(1-q(48)**2)>q(28)
    assert (q(51)-q(48)**2)/(1-q(51)**2)<q(38)
    r2=Q(647,1000)
    assert q(80)**2<r2
    assert (q(38)+q(20)*q(38)/q(80))/r2<1
    assert q(30)*q(38)/q(80)<q(28)
    assert 2*q(38)**2*(1+q(30))/r2<1
    # Checks for the four-cap constant and slope
    a=Q(1,36)
    assert q(140)/(1-q(280)*a)<q(152)
    assert q(40)-q(152)*a>Q(357,1000)
    assert q(40)+q(152)*a<Q(443,1000)
    assert q(152)/(q(40)*Q(357,1000))<q(1065)
    assert (8*(q(250)+q(1065)*a)**2+8*(q(1008)*a)**2)/(20*(1-2*a))<=q(250)+35*a
    z=Q(9597,10000)
    assert z*z*(1+q(7)*q(250))<(2-z)**2
    assert Q(5591,10000)**2>Q(5,16)
    assert 10**6*Q(3141,1000)*q(7)**5*z**4*(1+2*(1-z)/3)/(1920*Q(5591,10000)*q(40)**4)>v
    assert 5*Q(443,1000)/q(7)+q(40)+Q(886,1000)+q(7)*35/z<36
    # overcount at multiplicity five
    assert q(42)**5>q(11)**2 and q(6)**2>Q(1,300)
    err=2*q(6)*Q(1,300)**5/(32*120*q(33)**5*q(11))
    assert 10**6*err<Q(1,10**6)
    assert v-10**6*err*12/5>=h
if __name__=='__main__':check()

