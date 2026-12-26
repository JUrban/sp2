"""Clique and geometric constants."""
from common import *
def q(x):
    return Q(x,100)
def polynomial(dim,c):
    return sum(Q(w,10**7)*u for w,u in zip(c,ultras(dim,len(c)-1)))
def nonneg(f,a,b,n=40):
    # Bernstein verification on dyadic bisections
    assert n>0,(a,b,f)
    if min(bernpolys([f],a,b,f.degree()).entries())>=0:return
    m=(a+b)*Q(1,2)
    nonneg(f,a,m,n-1)
    nonneg(f,m,b,n-1)
coeffs=([7396056,27705683,47977666,53109980,36399579,15944290,0,0,0,2616409],
        [9742118,26973722,27820620,13814712],
        [9452310,20598443,12315548,0,0,1180585])
fs=[polynomial(5-j,c) for j,c in enumerate(coeffs)]
caps=(Q(505,1000),Q(373,1000),Q(318,1000))
ts=(q(22),-q(4),-q(17))
reg=(Q(1,2),Q(1,3),Q(1,4))
ys=[f((2*(j+1)*X-j)/(j+2)) for j,f in enumerate(fs)]
def check():
    for dim,cap,coeff,N in [(4,caps[1],[9990000,35471412,56227373,48877187,19948839,0,0,4248919,2421305],18),
                           (3,caps[2],[9990000,28849150,29192077,20553658,0,0,0,4391067],10)]:
        f=polynomial(dim,coeff)
        assert sum(coeff)<N*coeff[0]
        nonneg(-f,-1,cap)
    for j,f in enumerate(fs):
        nonneg(-f,-1,ts[j])
        nonneg(-ys[j],-1,q(22))
        nonneg(1-f,ts[j],reg[j])
        nonneg([11,6,4][j]-f.derivative(),ts[j],caps[j])
    c0,c1,c2=[Q(c[0],10**7) for c in coeffs]
    h0,h1,h2=[f(1) for f in fs]
    z1,z2=Q(1417,100),Q(597,100)
    b1,b2=2*c1*z1-h1,2*c2*z2-h2
    B=b1*b2-c2*z2**2
    assert b1>0 and 0<b2<7 and 0<B<104
    K=B*45*(45*c0-h0)-b2*45*c1*z1**2
    print('K4',float(K),'addition',float(K/15000000))
    assert K>=4800
    assert 104*22+7*144+864+576<=4800
    assert 7*384+2880<=5600
    assert Q(5600,15000000)+Q(16,10**7)*32*36<=Q(225,100000)
    assert Q(16,10**7)*32*204+(Q(4800,15000000)+4*q(3)/45)*17/4<q(3)
    # tetrahedron cap integral
    eta=Q(1,32)
    assert q(40)-q(50)*eta*q(280)/(1-q(280)*eta)>q(35)
    assert q(45)>q(40)+q(50)*eta*q(280)/(1-q(280)*eta)
    assert q(35)>2*q(45)**2*Q(3,4)
    # sum(lambda)=1.6+.4(.5 sum eps - sum E(i,j)*lambda(j)), negatives only
    sumlam=q(160)+q(40)*2*q(45)*eta
    det=Q(5,16)/(1-q(80)*eta)
    assert q(57)**2>det
    invlam=1/q(35)
    var=(invlam-1/q(45))**2/4
    qmean=(q(160)*4*invlam**2+q(40)*4*invlam**2+8*var)/(20*(1-2*eta))
    assert qmean<q(360)
    assert Q(929,1000)**2*(1+q(9)*q(360))<=(2-Q(929,1000))**2
    val=2*q(9)**4*q(30)*Q(929,1000)**4/(945*q(57)*(sumlam/4)**4)
    print('regular prefactor',float(val))
    assert val>=Q(2,10**6)
    assert Q(9,2)*q(45)/q(9)<32
if __name__=='__main__':check()
