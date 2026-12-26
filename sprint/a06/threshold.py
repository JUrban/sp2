"""Finite dimension threshold for the exponential angular theorem."""
from flint import arb,ctx
if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec=128

def a(x):
    return arb(str(x))


def interval(x,y):
    return arb(x).union(arb(y))


def pieces(x,y,n):
    x,y=a(x),a(y)
    return [interval(x+(y-x)*j/n,x+(y-x)*(j+1)/n) for j in range(n)]


# Include the wider dimension range of sharper.md.
w=interval(0,a('1e-10'))
d=interval(a('-5e-11'),a('5e-11'))
def R(z,g):
    # Right ratio of the reference product, omitting the bounded small-index factor.
    u=g-z/2
    return (((1+z-2*w)**2-4*d*d)/((1+z-2*w)*(1+z-w))
            *(1-2*w+z+u)/(a('.5')+z+u)
            *u/(a('.5')-2*w+u))


def low():
    def left(z):
        return z/(1+2*z-2*w)
    checks=0
    for g in pieces(.05999,.078,40):
        for z in pieces(0,.06,120):
            down=left(z)*left(z-w)
            mid=left(z)+left(z+w)
            # b(z)=1-left(z) <= 1 on nonnegative indices.
            fac=a('.999') if z>a('.0001') else a('.5')
            D=(R(z-2*w,g)*fac).lower()
            assert D>0
            assert down.upper()/D+mid.upper()+R(z,g).upper()<a('.30')
            checks+=1
    print('PASS low strips',checks)


def high():
    # z=2g+error with error >= -.001501 up to degree of the product.
    for g in pieces(.06,.078,20):
        z=2*g+interval(a('-.001501'),a('1e-10'))
        u=interval(0,a('.000751'))
        imb=interval(a('-.000001'),a('.000001'))
        ratio=((z+w)*(z+2*w)/((1+z-2*w)*(1+z-w))
               *(1-2*w+z+u)/(a('.5')+z+u)*u/(a('.5')-2*w+u))
        for t in [imb,-imb]:
            ratio*=(a('.5')-w+z/2+t)/(z/2+w+t)
        assert ratio<a('.004')
    print('PASS high strips')


def constants():
    rmin=(a('.06')/a('1.06')).sqrt()
    assert rmin>a('.23')
    assert 1/((1-2*w)*(1-4*w)).sqrt() < a('1.000000001')
    assert 2*(a('.078')*a('1.078')).sqrt()/a('1.156')*a('1.000000001')<a('.51')
    assert 2*(a('.06126')*a('1.06126')).sqrt()/a('1.12252')*a('1.000000001')<a('.5')
    assert (1+3*w)*a('1.078')/a('.06')<20  # h_k/h_{k-1}
    rmax=(a('.078')/a('1.078')).sqrt()
    amin=(a('1.156')-2*w)/a('.078')
    assert amin/rmax>50 and amin*rmin>1
    assert a('.99')*a('.5')*a('.029')/a('.58')*50>1
    assert (a('.5')-2*w)**2/(a('.5')-w)**2>a('.99')
    assert 3*(1+1/rmin)**2<108
    assert 108*2*100**2<10**8
    assert a('.5')/((a('.0005')-a('.00001')-6*w)/2)<2100
    assert a('.5')/((a('.05')-a('.00001')-6*w)/2)<30
    # divided difference
    b=a('6.75')*a('.30')**2*a('1.30')
    assert 200*b**200<a('1e-16') and b*201/200<1
    assert a('13.5')*a(200).root(200)<a(3).exp()
    assert a('1e8')*a('1e-16')<a('.01')
    # recurrence
    assert a('1.000000001')*2*a('.06')/(a('.06')-a('.00001'))<a('2.0004')
    assert (1-2*w/(1+a('.06')))>a('.9999')
    assert (a('2.000000002')+1)*a('.06')/(a('.06')-w)<a('3.1')
    q=a('3.1')
    for j in range(3,51):
        q=a('2.0004')-a('.9999')/q
        assert q<4
    assert q<a('1.03') and a('2.0004')-a('.9999')/a('1.03')<a('1.03')
    # product ratio
    assert 1/(1-4*w)**2<a('1.000000001')
    assert (a('.5')/(a('.5')-a('.000011')))*a('1.000000001')*a('-.25').exp()<a('.8')
    # transfer and code bound
    assert a('600e-11')+304*a('2e-9')+(a('.00001')-a('1e-11'))*(a('1.03')*a('.8').sqrt()).log()<0
    assert a('1.03')/rmin<5 and 1/(a('.8')*rmin**2)<25
    assert 4*5*5*25*2<a(20).exp()
    assert 20*4**49<a(80).exp()
    assert 2*a(-160).exp()<a(-120).exp()
    assert 25**2/(1-a('.51'))<1300
    assert 5200<a('18.8').exp()
    print('PASS finite constants')


if __name__=='__main__':
    constants()
    low()
    high()
