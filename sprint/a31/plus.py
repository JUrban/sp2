"""Refinement of the 5D certificate. Run after reading PLUS.md."""
from tangent import *
import graph
import morepairs
import rowcheck
import verify  # replays the baseline including Li's matrix tests
price=Q(1145,10**6)
def additional_marks():
    rows=json.loads((here/'tangentd.json').read_text())
    w=[A,Q(206,100),breaks[1],Q(218,100),Q(222,100),breaks[2],B]
    assert len(rows)==6
    for i,row in enumerate(rows):
        marked_segment=[0,0,1,1,1,2][i]
        p=[70,120,120,120,77,77][i]
        assert len(row)==13*7+1
        data=[Q(v,10**14) for v in row]
        r=data[-1]
        cc=[data[13*l:13*(l+1)] for l in range(7)]
        intercept=M[13,13]/2-quad(z-col(cc[0]),J)/2+r
        for l in range(1,7):
            intercept-=quad(col(cc[l]),inv[l])/2
        print('additional mark',i,float(intercept))
        assert intercept>price
        for k,(lo,j,hi) in enumerate(dom):
            v=ph[j]
            polys=[sum(q*f for q,f in zip(c,v)) for c in cc]
            polys[0]-=Ds[j]
            u=cosine(w[i+1],hi)
            args=[(-1,u,Q(0))]
            if k<4:
                args=[(-1,Q(3,10),Q(0)),(Q(3,10),u,Q(p if k==0 else 70,10**6))]
            for d,e in intervals(lo,hi,4):
                V=bernpolys(polys,d,e,6)
                for a,b,y0 in args:
                    for x,y in intervals(a,b,5):
                        Z=bernpolys(G[:7],x,y,6)
                        assert min((V*Z.transpose()).entries())+y0>=0
            if j==marked_segment and k in (1,2,3):
                for a,b in intervals(w[i],w[i+1],4):
                    assert min(bernpolys([sum(polys)-r],a,b,6).entries())>=0

def frame4():
    v0=col([f(2) for f in ph[0]])
    a2=quad(v0,As[2])
    a4=quad(v0,As[4])
    w2=(As[2]*v0*(1/a2)).entries()
    w4=(As[4]*v0*(1/a4)).entries()
    cc=[Q(v,10**14) for v in json.loads((here/'frame4.json').read_text())]
    assert len(cc)==14
    r=cc[-1]
    intercept=M[13,13]/2-quad(z-col(cc[:13]),J)/2+45*r
    print('frame-four intercept',float(intercept))
    assert intercept-price>Q(-4792,100000)
    for i in [0,4,5]:
        lo,j,hi=dom[i]
        v=ph[j]
        weight2=sum(q*f for q,f in zip(w2,v))
        weight4=sum(q*f for q,f in zip(w4,v))
        graph.nonneg(weight4-weight2,lo,hi)
        F=sum(q*f for q,f in zip(cc,v))-Ds[j]-weight4/1000
        if i==0:F-=r
        for d,e in intervals(lo,hi,6):
            assert min(bernpolys([F],d,e,6).entries())>=0
    mass=Q(4792,100)
    e2,e4=Q(215,1000),Q(24,100)
    assert e2**2*a2>2*price and e4**2*a4>2*price
    assert (mass+4*e2)/5<10
    assert G[2]**2==Q(1,14)+G[2]/3+Q(25,42)*G[4]
    assert (mass-45+e2)**2/3+Q(25,42)*e4**2 < (Q(525,100)-mass/14)**2
    for l,t in enumerate([8,6,5,Q(9,2),4],2):
        f=G[2]*G[l-2]
        for j in reversed(range(l+1)):
            a=f[j]/G[j][j]
            if j==l: assert a*45>=t*Q(525,100)
            assert a>=0
            f-=a*G[j]
        assert not f

def volume():
    q=graph.q
    eta=Q(1,28)
    assert q(50)*q(280)/(1-q(280)*eta)<q(156)
    assert q(40)+q(156)*eta<Q(456,1000)
    assert q(40)-q(156)*eta>2*Q(456,1000)**2*Q(3,4)
    assert q(156)/(q(40)*(q(40)-q(156)*eta))<=q(1135)
    assert q(156)/q(40)**2<=q(975)
    var=(q(1135)+q(975))**2*X**2/4
    qnum=8*(q(250)+q(1135)*X)**2+8*var
    graph.nonneg(20*(1-2*X)*(q(250)+35*X)-qnum,Q(0),eta)
    z0=Q(949,1000)
    assert z0**2*(1+q(9)*q(250))<(2-z0)**2
    assert Q(9,2)*Q(456,1000)/q(9)+q(80)+q(92)+q(9)*35/z0 <28
    assert Q(5591,10000)**2>Q(5,16)
    assert 2*q(9)**4*q(30)*z0**4/(945*Q(5591,10000)*q(40)**4)>Q(236,10**8)
    # Five-cap upper bound
    assert q(34)**5>q(6)**2
    assert (Q(169,100)-Q(5,3))**5/(2**5*120*q(31)**5*q(6))<Q(11,10**9)
    v=Q(236,10**8)
    h=Q(2344,10**9)
    assert v-Q(7,5)*Q(11,10**9)>=h
    assert h*5600/24+v*28*36<=Q(3,1000)
    assert v*28*204+(h*4800/24+4*q(3)/45)*17/4<q(3)
    assert Q(4880)*h/24+Q(670,10**6)>=price

if __name__=='__main__':
    additional_marks()
    morepairs.payments()
    frame4()
    rowcheck.check('xrow.json',[0,Q(9,2),8,6,5,Q(9,2),4],Q(670,10**6))
    volume()
    V=verify.V
    C=R**5*V-M[13,13]/2+price
    print('Cropped volume',C)
    print('Crop alone',V/C)
    print('With a19 p=8e-6',V*(1-Q(8,10**6))/C)
    assert C>Q(1043611684706035,10**14)
    assert V/C<Q(504381954615335,10**15)
    assert V*(1-Q(8,10**6))/C<Q(504377919559698,10**15)
