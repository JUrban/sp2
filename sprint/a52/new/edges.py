"""Directed changed detour constants and the corresponding wider contour."""
from spec import I,hull,log,log2,sq,half,mod,pi,D,src
import sys
sys.path.insert(0,str(src/'a52/lower'))
import wide

Y,C=I('2.13758'),I('.3124486')
poles=[tuple(map(I,row)) for row in [
    (".042",".000111",".024"),(".0985",".000961",".057"),
    (".2481",".01618",".14"),(".4699",".000767",".042")]]
factor=1+4*sum(w for _,w,_ in poles)
H=(pi*Y).cosh()
b=pi*C*factor/(2*sq(H))
lam=I('.009')
Amax=27
d=Amax*b


def detour():
    y=Y
    t=(-pi*Y).exp()
    lower=(1+t*t)*(1/pi-(y+1/(3*pi))*t*t/3
           +(2*log(1-2*y*t)-log(1+t*t))/(4*t)+y)
    x=(y+t/2)/(1-2*y*t)
    assert lower>C and x-1/(4*x)>D
    print("Midline",lower.display(12),(x-1/(4*x)).display(12),"slope",b.display(18))
    assert 412<H<413 and I('3.09211e-6')<b<I('3.09212e-6')
    assert (pi*Y).tanh()>I('.99999')
    assert Y+(1/sq(H)-log(I('.69')))/(2*pi*I('.99999'))<I('2.4')
    assert C/H*(1+2*sum(w/r for _,w,r in poles))<I('.0012')
    assert all(I('.55')-B>r for B,_,r in poles)
    assert sq(H/56)-1>49
    assert pi*d/(1-sq(pi*d)/2)<I('.001')<(pi*I('1.5')).tanh()
    assert (pi*I('1.95')).cosh()/H<I('.56')
    assert 1/sq(I('.56'))-1>1
    assert (pi*I('1.5')).cosh()<I('55.67') and (pi*I('.51')).cosh()<I('2.6')
    z=sq(I('55.67')/412)
    mult=(1+I('1.25')*z)/((1-z)**2*(1-z).sqrt())
    assert I('55.67')*mult<60 and I('2.6')*mult<3
    assert (1-sq(pi*I('.0001'))/2)/factor>I('.9')
    assert I('.6')/(pi*I('.69')*(2*pi).tanh())<I('.3')
    T=I('.001213')
    u=I('.04')
    assert t<T
    assert I('2.4')**2+I('.54')**2<(1-T*T)/(2*pi*T)
    assert 1/(Y*Y+I('.25'))<I('.208')
    assert (I('.208')*u).exp()<I('1.01') and 1/I('1.01')>I('.99')
    assert 1-sq(pi*u)/2>T
    assert (1-pi*(2*Y*Y+I('.5'))*T)*(1+1/(4*I('2.42')**2))>1
    assert (I('2.4')+T/2)/(1-I('4.8')*T)<I('2.42')
    assert Y/(I('2.4')**2+(I('2.4')**2+u**2)**2)>I('.05')
    assert pi*pi*T*(1+T*T)/(1-T*T)**2<I('.013')
    assert I('1.48')*I('.208')<I('.31')
    w=(I('2.4')**2+I('.54')**2).sqrt()
    assert w<I('2.5') and 3*w+2*w*T*T<I('7.5')
    curvature=(2*pi*T+(5*pi**2+4*pi)*5*T*T/(1-5*T)+((5*pi+2)*T/(1-5*T))**2
                +2*pi*pi*T*T/(1-T*T)**2+2*pi*T**3*(1+3*pi*I('2.5'))/(1-T*T)**2)
    assert curvature<I('.009')
    t=I('.208')*u/2
    assert t.sinh()/t<I('1.00001')
    loss=I('1.00001')*((Y*Y+I('.25')+u*u)*(1+T*T)).sqrt()/((1-5*T)*(Y*Y+I('.25')))
    assert loss<I('.46')
    assert I('.0045')+I('.46')**2/(2*(1-sq(I('.46')*u)))<I('.111')
    assert I('.111')*413/(C*sq(pi*I('.99999')))<I('16.8')
    assert (1+5*T)/(Y*(1-T))<1
    print("Curvature and modulus",curvature.display(),loss.display())


def crossing():
    # Keep every inequality from ../lower/wide.py except where the first
    # displacement parameter or the new b, lambda ranges enter. Recheck
    # parameters and displacement explicitly. Reuse the remaining routines.
    wide.l=wide.b=b
    wide.rho=b.sqrt()
    wide.d=d
    wide.dmin=3*b
    wide.lam=lam
    p,T,K=wide.p,wide.T,wide.K
    assert d<I('.000084') and p*(1-b)>I('.6366')
    k=lam+Amax*d.sqrt()
    assert k<I('.32')
    assert 4*sq(K)*Amax*d*d.sqrt()+1+lam<I('1.01')
    assert 16*sq(K)*Amax*d*d.sqrt()<1
    assert 2*d/K<I('.0002') and 6*d.sqrt()/sq(K)<I('.072')
    assert 1-I('1.01')+44*I('1.01')**2*b<0
    assert 1-I('.65')-50*b-k>0 and p-38*d>I('.5')
    assert I('.011')-327*b>I('.008') and I('.31')-327*b>I('.3')
    assert (1/(1+I('.01')**2)-164*d)/2>I('.31')*(1+d)
    assert (I('.5')-164*d)/2>I('.011')*(1+d)
    assert log2/2-26*d>I('.011')*(1+d)
    assert I('.0012')+b+I('2.02')*b*6<I('.0013')
    assert 1+88*d+6*b+I('.0002')+38*I('2.02')*b<I('2.5')
    assert I('.0002')+(6+38*I('2.02'))*b<(I('2.5')-T*T)/2
    assert I('.7')*T*T+87*b/wide.v0<I('2.5')
    assert 87*b/I('.02')<I('2.5')-T*T
    assert 88+300*p+500*b+I('.072')<280
    assert 18+38*p+120*b+I('.0002')<62
    assert 7+8+I('.0012')/I('.05')+k*b<16
    assert b*d+lam*b*(1+d)+K*sq(d)<I('1e-6')
    assert 1+d<I('1.0001') and I('2.2')/(1+I('2.2')**2)-8*d>I('.35')
    y0,t0=I('.025'),I('1.15')
    for A in (3,Amax):
        assert I('.5')+2500*A*b+I(1)/A-K+K**3*A*b/sq(y0)<0
    assert pi.tanh()/2-8*d>I('.48') and pi.tanh()-5*d>I('.98')
    assert (d*d+y0*y0).sqrt()<I('.0251')
    assert I('1.8')*d+16*(d*d+y0*y0)/3+I('.5')<K*t0/(K*K+t0)
    assert (2*T**3/3+I('10.3')*d+83*t0*d)/pi<I('.83')
    v=I('.83')
    assert sq(v+16*b+v*v*K*K/2)/(2*v*v)<K
    assert I('1.8')+I('.5')+16*b<I('2.4')
    rho=b.sqrt()
    m=wide.m
    # The local Z'' bound from the edge series is stronger than 38 here.
    assert wide.v0<I('1.4')*rho<I('.01')
    assert I('.55')*sq(I('1.4'))+I('1.01')/(T-I('3.5')*I('1.4')*rho)<I('1.76')
    assert p-I('1.76')*b>1/I('1.58') and I('1.76')*b<I('.5')*I('.01')**2
    cost=2*I(2).sqrt()/3*I('1.58')*I('1.76')*I('1.76').sqrt()
    assert cost<I('3.49') and lam/rho-I('3.49')>I('1.5')
    assert I('.46')*lam/rho>I('1.5')
    assert (I('1.5')-Amax*rho)*m*b*rho>log(10*m*m/(I('.001')*3*b))
    assert 2*sq(d).exp()<I('2.001')
    for f in (wide.series,wide.kernel,wide.pole):
        f()


def gains():
    m0=I(5*10**10)
    assert 284/sq(3*b)<I('6.2e12')
    assert I('1.91')+log(284)/2>d*(log(2*pi*I('6.2e12'))-1)/2
    for n,A,L in [(10**11,27,690105),(2*10**11,21,1191780),(4*10**11,16,1526705),
                  (10**12,11,1804308),(2*10**12,9,1935738),(4*10**12,7,2023454),
                  (10**13,5,2096585),(2*10**13,4,2131399)]:
        m=I(n)/2
        step=A*b
        tau=m*sq(step)
        assert 3<=A<=Amax and tau>284
        eta=lam+A*step.sqrt()+(I('2.4')*A**3*b+16*b+(I('2.41')+log(tau)/2)/(m*b**2))/(A-1)
        assert lam<eta<1
        gain=(-log(1-(1-eta)*b)+log(2*pi*m)/(2*m))/(2*log2)
        assert L<10**12*gain<L+1
        print("n",n,"A",A,"gamma",(1-eta).display(7),"gain",gain.display(16))
    for n in (2*10**12,4*10**12,2*10**13,2*10**14,2*10**15,2*10**16,2*10**20):
        tau=I(n)*sq(b)/2
        assert tau>I('4.45')
        eta=I('3.65')*b.sqrt()+112*b+(I('3.35')+log(tau)/2)/tau
        gain=(1-eta)*b/(2*log2)
        print("a55 n",n,"gain",gain.display(16))

if __name__=='__main__':
    detour()
    crossing()
    gains()
