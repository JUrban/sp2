"""Interval checks for the uniform 1/4 comparison."""
from verify import arb,ctx,T,moments,shifted
ctx.prec=128


def test(n,D):
    # n is the smallest dimension for this choice of D.
    D = arb(D)
    t = arb(n)
    pi = arb.pi()
    z = arb('1.38')
    h = arb(T)/(n-1)
    C = 1/(2*(t-1)*(1-h/3))
    Q = h.cosh()/(arb('1.09')*(n-1))
    Lc = arb('2.04')/(n-1)
    S = Lc-(-D/(n-1)).exp()/(2*(n-1))
    assert arb('.545')*(-D/(n-1)).exp()>arb(1)/2
    assert T*T*h.cosh()/(2*(n-1)) < arb('.545')*(T-D)
    assert Q*T < 1 and arb('.565')*T*(1+C*T)/(n-1)<arb('.435')

    # Rayleigh quotient on a sine vector supported on the final block
    x = arb('.06')-z/t**(arb(2)/3)
    assert 1/(2*(1+2*x)**2*(x*(1+x)).sqrt()) < arb('1.73')
    q = ((arb('1.73')*z*t/(n-2)+arb('.455')*pi**2/(2*z*z))/t**(arb(2)/3)
         +(1+arb('.11')*pi**2/z**3)/t)
    assert q<arb('.015')
    V = arb('1.123')**2*arb('.91')*q/(12*(1-arb('.455')**2)**2)
    Hc2 = (V+1/t)*((arb('.55')+q)*t/(n-1))**2
    Wc3 = (V.sqrt()*(arb('.55')+q)*t/(n-1))**3
    assert Hc2<arb('.00078')
    assert (1-2*D*Hc2.sqrt()/3
            -(Lc*D).exp()*(arb(16)*2/(n-3)).max(Hc2*D**2)/2)>arb('.91')
    m = moments(arb(T))
    small = moments(D)
    p2 = shifted(small,D,2)
    p3 = -shifted(small,D,3)
    for v,low in ((arb(0),[arb(0)]*9),(D,small)):
        tail = [a-b for a,b in zip(m,low)]
        neg = [shifted(tail,v,j) for j in range(9)]
        p = p3+3*(v-D)*p2
        if v==0:
            assert p < 0
            corr = arb('.91')*p
        else:
            assert p > 0
            corr = arb('.91')*(1-D/(2*(n-1)))**3*p
        hmult = neg[3]+3*C*neg[4]+3*C*C*neg[5]+C**3*neg[6]-corr
        assert hmult > 0
        wmult = neg[4]+4*C*neg[5]+6*C*C*neg[6]+4*C**3*neg[7]+C**4*neg[8]
        sqextra = 2*C*neg[3]+C*C*neg[4]+2*Q*(v*low[2]-low[3])/5+3*Q**2*m[4]/35
        bound = (v*m[0]-m[1]+Q*m[2]/5+S*shifted(m,v,2)+Lc*sqextra
                 +Hc2*hmult+2*Wc3*wmult/3)
        print(n,D,v,bound)
        assert bound < 0


if __name__ == '__main__':
    test(4096,'3.98955')
    test(4600,'3.9904')
    r = (arb('.06125')/(1+arb('.06125')-arb(2)/4096)).sqrt()
    p = r*r/(1+r*r)
    assert p<arb('.055') and 2*(p*(1-p)).sqrt()<arb('.455')
    p0 = arb('.06')/arb('1.12')
    assert 2*(p0*(1-p0)).sqrt()>arb('.45')
    for D in (arb('3.98955')*4600/4599,arb('3.9904')):
        bound = (1+r*r)*((1+r)*(1-r*r)/(2*(1+r*r))*4096/4094-D/2).exp()
        print('Uniform ratio',bound)
        assert bound < arb(1)/4
