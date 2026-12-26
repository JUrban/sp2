"""Directed proof of the polynomial tilt and the height-dependent bank inequality."""
from flint import arb as A, acb as C, acb_series as Series, arb_series as RealSeries, ctx
from data import terms,vertices
from pathlib import Path
import importlib.util
path=Path(__file__).resolve().parents[1]/'secant/cert.py'
spec=importlib.util.spec_from_file_location('earlier',path)
secant=importlib.util.module_from_spec(spec)
spec.loader.exec_module(secant)
if not __debug__: raise RuntimeError("Enable assertions")
ctx.prec=144
pi=A.pi()
Y=A('2.135625')
c=A('.3124226')
H=(pi*Y).cosh()
params=A('.00148'),A('.0002'),A('.000037')
k,l,h=params
d1=1+k+2*l+5*h
d3=-k-3*l-9*h
d5=l+5*h
d7=-h
profile=[(A(v)/10**8,A(x)/10**8) for v,x in vertices]
poles=[tuple(A(c)/10**12 for c in row) for row in terms]
parts=[(C(t,e*b)**2,d) for b,t,d in poles for e in (1,-1)]
slope=d1+4*sum(d for b,t,d in poles)
b=pi*c*slope/(2*H*H)

def straight():
    start=vertices[-1][0]
    assert start==55000000
    for i in range(5500,10000):
        x=A(i)/10000
        u=A(i+1)/10000
        y=(H/(1-x*x).sqrt()).acosh()
        t=(-y).exp()
        y/=pi
        lower=(1+t*t)*(1/pi-(y+1/(3*pi))*t*t/3
                      -(1+t*t).log()/(4*t)+(1-2*y*t).log()/(2*t)+y)
        assert lower>c*(1+4*u*u*(k+4*u*u*(l+4*u*u*h)))
    print("Straight banks",10000-5500)

def scalar():
    assert A('1.1145288234679')<slope<A('1.1145288234681')
    assert vertices[0]==(0,0) and vertices[-1]==(55000000,0)
    assert all(0<x<26000000 for v,x in vertices[1:-1])
    assert sum(abs(y-x) for (u,x),(v,y) in zip(vertices,vertices[1:]))<52000000
    for B,T,d in poles:
        assert 0<d and 0<T<B<A('.55')
        assert (1+T*T-B*B)**2+4*T*T*B*B<1
        assert B*B+T*T<A('.345') and T+B<1
        assert any(u<B<v and T<x+(y-x)*(B-u)/(v-u)
                   for (u,x),(v,y) in zip(profile,profile[1:]))
    assert (2/pi)*(1-b)>A('.636615')
    assert A('3.1e-6')<b<A('3.3e-6')
    assert 409<H<410
    assert (d1+abs(d3)+abs(d5)+abs(d7)+sum(d for sq,d in parts))*c/H<A('.0012')
    assert (1+A('.125'))*c/H<A('.0012')
    assert d1-(3*abs(d3)+5*abs(d5)+7*abs(d7))>A('.99')*d1
    assert (pi*A('.0001')).cos()*A('.99')>A('.9')
    e=(A('55.67')/409)**2
    mult=(1+A('1.345')*e)/(1-e)**A('2.5')
    assert (3*abs(d3)*e+5*abs(d5)*e**2+7*abs(d7)*e**3)<A('.0002')
    assert A('55.67')*mult*A('1.0002')<60 and A('2.6')*mult*A('1.0002')<3
    assert A('.037')*(1+A('2.031')**2)>A('.18')>A('1.0258')*A('.165')
    assert A('1.23')*A('.2004')<A('1.0258')*A('.2405')
    print("Scalar tilt and poles",len(poles),"slope",slope.str(14),"b",b.str(14))
    print('Previous geometry for comparison, including the previous slope')
    secant.bank_checks()
    secant.b=b
    print('New crossing with b =', b.str(14))
    secant.crossing()
    secant.gains()
    assert 2*A('.00122')**5*3/5/(1-A('.00122')**2)<A('4e-15')

def real(z):
    return RealSeries([z[0].real,z[1].real],2)
def sq(z):
    return RealSeries([abs(z[0])**2,2*(z[0].conjugate()*z[1]).real],2)

def diff(a,ad):
    z=Series([a,ad],2)
    s=(1+z*z).sqrt()
    j=s-z
    t=s/(H+(H*H-s*s).sqrt())
    xi=C(0,1)*t
    W=A('.5')+t.log()/C(0,pi)
    Z=C(0,1)*W/(W-1)*(1+xi)/(1-xi)
    E=real((1+(2*W-1)*xi).log()-(1-xi).log()
           -2*xi*(W+C(0,1)/pi)-2*xi**3*(W+C(0,1)/(3*pi))/3)
    r=sq(Z).sqrt()-1
    penalty=(1-r*r/sq(Z-C(0,1))).log()/2
    value=real(j*(d1+j*j*(d3+j*j*(d5+j*j*d7))))
    F=E+penalty-c/H*value
    aa=a*a
    q=C(0)
    if ad==0:
        for B,d in parts:
            q+=d/(aa-B)
        out=(a*q).real+value[0]
        return F[0]-c/H*(a*q).real,out
    for B,d in parts:
        q-=d*(aa+B)/(aa-B)**2
    return F[1]-c/H*(ad*q).real,(ad*q).real+value[1]

def arcs():
    n=0
    for (u,y),(v,z) in zip(profile,profile[1:]):
        assert v>u
        g=C(y,u)
        w=C(z-y,v-u)
        def verify(l,r,depth=0):
            nonlocal n
            t=l.union(r)
            m=(l+r)/2
            a=g+w*t
            X,V=a.real,a.imag
            R=X/V if u>0 else z/v
            Q=1+X*X-V*V
            P=2*(1-R*R)-V*V*(1+R*R)**2
            Qp=Q+X*X*V*V
            U=X*V/(A('.99999')*pi*Qp)
            ok=(Q>A('.69') and P>0 and V*V+X*X<A('.36') and U<A('.04')
                and P*(1+P*V*V/2+(P*V*V)**2/3)*Qp*A('.99999')>(A('.962')-A('.66')*U)*R)
            if ok:
                f,h=diff(g+w*m,C(0))
                df,dh=diff(a,w)
                price=h+dh*(t-m)
                if f+df*(t-m)>A('4e-15') and 0<price<A('1.125'):
                    n+=1
                    return
            assert depth<28,(u,v,t,ok)
            verify(l,m,depth+1)
            verify(m,r,depth+1)
        verify(A(0),A(1))
        print("Arc through",float(v),"total cells",n,flush=True)
    print("PASS",n,"directed arc checks")

if __name__=="__main__":
    scalar()
    straight()
    arcs()
