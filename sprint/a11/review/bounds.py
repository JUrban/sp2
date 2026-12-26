"""Small exact checks of numerical inequalities used by the audited proofs."""
from fractions import Fraction as F
from math import comb

if not __debug__:raise RuntimeError('Assertions required')
def e(n):return F(1,10**n)
rt=F(1415,1000)
assert rt**2>2
pi=F(314,100)
vol={5:8*pi*pi/15,6:pi**3/6,7:16*pi**3/105}
cell_square={5:4,6:3,7:2}


def chart(n,d,k,r=500):
    # The integration test at the indicated chart radius, squared.
    hits=d-k+2 if k!=5 else 11
    left=2*F(hits,hits+k)*F(r-2,r+4)**n
    right=F(n+2,2)/vol[n]
    ratio=left**2/(cell_square[n]*right**2)
    assert ratio>1
    print('Chart',n,'omitted',k,'radius',r,'squared ratio exceeds',int(1000*ratio),'/ 1000')


def drift(t,a,N,b):
    assert N*t+rt*comb(N,2)*a<b and N*a<b


def five():
    for a,b in [(2400,1160),(540,230)]:
        sigma=[]
        for k in (a,b):
            rho=e(k)
            s=e(k//2-20)
            assert s*s==10**40*rho
            assert 20*rho<e(3) and (s-10*rho)**2>20*rho
            assert 10*20000*rho+10*rho<10**6*rho
            assert 10*(51*e(4)*s+2*10**7*rho)+10**6*rho<s
            assert e(8)*s*s/400>10**8*rho
            assert 5*10**6*s<e(6)
            sigma.append(s)
        assert 2*e(a)+2*10**6*sigma[0]<e(b)/10
        assert (2**5-1)*3000<10**6
    assert (rt-e(6))**2>F(49,25)
    assert 2*e(2400)+2*10**6*e(560)<e(540)
    assert 2*10**6*e(95)<e(88)
    drift(e(2400),e(88),10**7,e(73))
    assert 2600**2<2*4*10**6
    assert 2*2605*e(73)<e(65)
    chart(5,12,5,2500)
    assert 45**2*3*10<10**6
    assert 9**10*10**7*e(65)<1
    assert (e(27)-10**6*e(65))**2>10**7*e(65)
    print('35/17 alignment and admission bounds passed')


def degree():
    rows=[(5,40,19,10,3,F(49,2),F('2.828')),
          (6,72,36,16,9,49,F('4.61')),
          (7,126,61,16,20,92,F('7.98')),
          (6,72,39,17,7,49,F('4.61')),
          (7,126,64,23,20,92,F('7.98'))]
    for n,N,B,a,b,K,U in rows:
        k=B+b+F((N-B-b)*b,N-a+b)
        assert k<K
        assert (U*(1+e(7)))**2*cell_square[n]<2**n
        print('Dimension',n,'degree',B,'mixed',k,'below',K)
    assert 2*(1+rt*(600+12600))<10**5
    assert 3*(1+rt*(10**20+4000))*e(85)<e(50)
    assert 3*(1+rt*(10**15+12600))*e(36)<e(16)
    drift(e(80),e(72),42,e(68))
    assert 2*e(68)+e(85)<e(65)
    drift(e(31),15000*e(31),128,e(22))
    drift(e(31),15000*e(31),21**7,e(7))
    drift(e(31),15000*e(31),41**7,e(3))
    assert 86+F(40*15,126-39+15)==F(1562,17)<92
    assert 77+F(49*6,126-39+6)==F(2485,31)<92
    assert 43+F(29*4,72-17+4)==F(2653,59)<49
    for t,b in [(-F(1,8),5),(-F(7,8),1)]:
        u=t+e(7)
        assert 6*(1-u*u)<b*(1-u-10*e(36))**2
    assert 20*5+6*20+8*4<39*4+5*(100-39*2)
    assert 31*2*10**8*e(31)+rt*102*15000*e(31)<e(20)
    assert 126*5*20000*e(36)*10**6<2*e(23)
    assert 81*F(399,2)<150**2 and 2*e(23)*150+10**5*e(36)<e(20)
    assert 20*e(20)<e(18)/2
    assert 656*39<160**2
    assert 64*(352+8*11*10+16*30)<352**2
    assert 64*(6*47+30*32)<(6*47)**2


def cross():
    chart(5,12,3)
    drift(e(80),e(70),10**7,e(56))
    assert 10*3*3*10**8<10**10
    assert 4*(960+2620)+80+10<10**5
    assert (F(3,10)-F(1,2))**2+4*F(3,10)**2==F(2,5)
    assert (F(1,3)**2+4*F(2,3)**4)==1-F(4,27)*F(2,3)
    assert 100*400*100*e(50)<e(32)/4000
    assert 10**7*3*e(32)*120000+e(18)*2*10**10<5*e(7)


def cluster(n,g,m,roots):
    coeff=[F(1)]
    for r in roots:
        coeff=[x-r*y for x,y in zip([0]+coeff,coeff+[0])]
    coeff+=[F(0)]*(5-len(coeff))
    c0,c1,c2,c3,c4=coeff
    assert c2>=0 and c3>=0 and c4>=0
    assert c1+3*c3/(n+2)>=F(1,10)
    assert m*(c0+c2/n+3*c4/(n*(n+2)))==sum(coeff)
    assert sum(i*abs(x) for i,x in enumerate(coeff))<=20
    a=1-1/g
    assert roots[-1]==a
    loss=e(45)
    for r in roots[:-1]:
        assert r<-F(1,5)
        loss*=(-F(1,5)-r)
    assert loss>e(47)
    assert 20*m*m*e(72)<e(47)
    assert 200*m*m*e(72)<e(64)


def arbitrary():
    for n,d,k in [(5,12,4),(6,20,6),(7,32,8)]:chart(n,d,k)
    for a in (3000,1400):
        s=e(a//2-50)
        assert 20*(201*e(6)*s+2*10**13*e(a))+10**12*e(a)<s
        assert e(20)*s*s>10**13*e(a)
        assert e(29)*s>100*e(a//2)
    assert 20*201*e(15)*rt<e(8)
    assert (2**7-1)*3000<10**6
    assert F(14,6)**6<100**2
    drift(e(3000),e(640),10**8,e(620))
    assert 126*600**2<2*3*10**7
    assert 40*10**8+40*10**4<10**11
    for u,b in [(e(600),e(280)),(e(110)+e(600),e(45))]:
        assert 4*10**11*u<(b-10*e(600)/e(75))**2
        assert e(8)*(e(75)-10**11*u)/2-10**12*u>e(9)*e(75)
    assert e(9)*e(32)/2>e(43)
    assert F(1,2)/(4*F(123,100)**4)>F(2,100)
    assert F(2,100)*e(43)-e(73)>e(45)
    cluster(5,F(1),10,[-F(1),F(0)])
    cluster(5,F(5,4),16,[-F(3,5)]*2+[F(1,5)])
    cluster(6,F(4,3),27,[-F(1,2)]*2+[F(1,4)])
    cluster(7,F(3,2),56,[-F(1)]+[-F(1,3)]*2+[F(1,3)])
    assert (1+52*rt)**7<9**20
    assert 91**7<10**14
    assert 10**7*3*e(32)*10**14+2*10**19*e(26)<5*e(7)
    print('Cross, cluster, drift and loss bounds passed')


if __name__=='__main__':
    five()
    degree()
    cross()
    arbitrary()
