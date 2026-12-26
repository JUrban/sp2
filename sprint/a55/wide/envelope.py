"""Directed dual-envelope checks at m = 2*10^9 and above."""
from flint import arb as Q,ctx
from math import isqrt
ctx.prec=200
if not __debug__: raise RuntimeError("Enable assertions")

m = Q(2*10**9)
pi = Q.pi()
T = pi/2
p = 1/T
e = Q(1).exp()

def sine():
    # Bound max j-cell integral by the phase distance from the closest
    # sine minimum. Each summand is rounded upwards in units 10^(-15).
    N,M=200,100
    D=2*M*N**3
    scale=10**15
    cells=[]
    def z(i):
        return max(0,3*i*N*N-i**3)
    for j in range(1,isqrt(3*N*N)+2):
        a,b=sorted([z(j-1),z(j)])
        cells.append((a,b,j))
    for L,R in ((1,2),(2,12)):
        best=0
        for i in range(L*M,R*M):
            total=(123*M*scale+1000*i-1)//(1000*i)
            for x,y,j in cells:
                low,high=2*i*x,2*(i+1)*y
                # Nearest center at or below low, and the next center.
                prev=((low+D)//(4*D)*4-1)*D
                dist=min(low-prev,max(0,prev+4*D-high))
                val=max(0,D*D-dist*dist)
                if L==1:
                    if j==1:
                        assert val==0
                        continue
                    u,v=1,j-1
                elif j<=N:
                    u,v=2*j,3*N*N-j*j
                else:
                    u,v=1,j-1
                total+=(val*u*scale+v*D*D-1)//(v*D*D)
            if total>best:
                best,index=total,i
        C=3/(2*pi)-1/(3*pi*pi)
        bound=Q(best)/scale+(C if L>1 else 0)
        print("Sine range",L,R,"maximizing cell",index,bound.str(12))
        assert bound<Q("1.11")
    assert pi/3<Q("1.11")
    assert 2/(3*Q(3).sqrt()*pi)<Q(".123")
    c=Q("1.12")
    assert C+Q("1.5").log()+c.log()+4/(36*pi*c*(c*c-1))<Q("1.11")

def saddle():
    sigma=Q(".000794")
    assert m*sigma**3>1
    assert Q(".31")-19*sigma>Q(".29")
    assert Q(".01")/(T/100).tanh()-p>Q("1e-5")>2*sigma**2
    assert (T*T+38*sigma)/2<Q("1.25")
    v=Q(".002")
    w=Q(".02")
    assert (T-Q("3.5")*w-Q(".015"))/2-19*sigma>Q(".65")
    r=Q(".77")
    fifth=24*11/r**4+120*12*p/r**5
    assert 7*pi**4/60+16*p*T**5/5+w*fifth<150
    assert 7*pi**4/60+16*p*T**5/5+v*fifth<100
    assert 2*T*T/3-100*v-300*v*v-38*v>Q("1.36")
    assert (2*T*T/3+100*v+300*v*v)/6<Q(".31")
    assert T/Q("2.97")<Q(".55") and Q(".55")*T<Q(".87")
    assert (Q("1.65")+150*v+300*v*v)/(6*(m*v**3).sqrt())<Q(".083")
    assert (Q("1.65")+2800*w)/(6*(m*w**3).sqrt())<Q(".077")
    assert 1-Q(".87")**2/(4*Q(".68"))-15*Q(".31")**2/(16*Q(".68")**3)>Q(".43")
    assert 1-15*Q(".083")**2/(16*Q(".65")**3)>Q(".43")
    assert 1-15*Q(".077")**2/(16*Q(".29")**3)>Q(".43")
    for g,h,four in [(Q(".65"),sigma,sigma),(Q(".29"),1/(m*w).sqrt(),1/(m*w*w))]:
        E=2*h/g+(pi/g).sqrt()*(h*h/(2*g)+315*four/(4*g**2))
        print("Gaussian cost",E.str(12))
        assert E<Q(".34")
    r = Q(".01")/sigma
    assert Q(".29")*r*r>(1000*(pi*m).sqrt()).log()
    assert Q(".29")*r*r>(1000/(Q(".29")*r)).log()
    assert Q(".43")*(pi/Q("1.25")).sqrt()-Q(".342")>2*pi*Q(".05")

def dilation():
    sm=m.sqrt()
    L,Y=Q(16),2/sm.sqrt()
    assert L/sm<Y<Q(".01")
    assert 2*e*m/((m-1)/12)**2+4/(m/8)<1
    assert (2*pi).sqrt()+25/sm<3
    assert 2*(pi/2).sqrt()/(L*(L**2/2)**2)<Q(".0001")
    assert (1-1/m).sqrt()-1/sm>Q(".999")
    assert Q(".999")**2/(2*(1+2/sm))>Q(".49")
    assert 4*Q("-.49").exp()/(1-2/sm)**2<Q("2.52")
    assert 2*T**5/15+7*pi**4/1800+192*(T+1)*Y**2/(1-4*Y**2)<2
    assert Q(".91")*pi**2*Q(".01")/(6+pi**2*Q(".09"))>1/Q(80)
    assert Q(".25")*pi**2*Q(".09")/(6+pi**2*Q(".09"))>1/Q(80)
    assert Q(".99")*Q("1.6")*Q(".98")-Q(".04")>Q("1.5")
    assert 6/Q("1.5").sqrt()<5
    costs=[Q(".0001"),(29*L+Q("2.4")*L**3/3)/sm+L*L/m,Q("2.52")/L,
           240/sm+2/(m*(Q(2).log()-Q(".5"))),5*(1+2/m)/(m*Y**3).sqrt(),
           (1+2/m)*(Y**2/2+2*Y+2*m*Y**5/5)]
    print("Mellin costs",*(x.str(10) for x in costs))
    assert sum(costs)<Q(".448")
    assert (pi/2-Q(".448")-Q("1.11")*(1+2/m))*e/pi>Q(".01")
    assert T/2-1-(T/2).log()>Q(".02")
    assert 2*e*m/(Q(".02")*(m-1))**2<Q(".001")
    assert 4*Q(2).log()/Q(".009")<309
    assert 20*sm*(4+309*m)+309*m<m*m

if __name__=="__main__":
    for f in (sine,saddle,dilation):
        f()
        print(f.__name__,"PASS")
