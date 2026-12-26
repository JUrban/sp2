"""Uniform inverse-square tail estimate."""
from rate import box,arb,ratio,weights,test,red

G=list(map(arb,[1,0,8,0,-42,0,68,0,-47,0,12]))
Z=box('.09','.121')
U=box('.00033','.015')
W=box(0,'.00001')
D=box('-.0005','.0005')
B=arb('.5')

def square(x):return x*x

def dj(z,u,d,w):
    # Derivative of the log derivative of the positive ratio.
    x=(-1/square(B+z+2*w)+1/square(B+z)-1/square(z+w)-1/square(z+2*w)
       +1/square(1+z)+1/square(1+z+w)
       -B*B/square(1+z+u)+B*B/square(B+z+u+w)
       -B*B/square(u)+B*B/square(B+u-w))
    for a in [d,-d]:
        x+=-B*B/square(B+z/2+a)+B*B/square(z/2+a+w)
    return x


def estimates(z,u,d,w):
    def a(z):return z/(1+2*z-2*w)
    def b(z):return (1+z)/(1+2*z+2*w)
    def A(z):return 1/z-2/(1+2*z-2*w)
    def B(z):return 1/(1+z)-2/(1+2*z+2*w)
    def da(z):return -1/square(z)+4/square(1+2*z-2*w)
    def db(z):return -1/square(1+z)+4/square(1+2*z+2*w)
    v,m,p,dv=weights(z,u,d,w)
    j=ratio(z,u,d,w)[1]
    j0=ratio(z-2*w,u+w,d,w)[1]
    xm=A(z)+A(z-w)-j0
    xp=B(z)+B(z+w)+j
    d2=(m*(square(xm)+da(z)+da(z-w)-dj(z-2*w,u+w,d,w))
        +p*(square(xp)+db(z)+db(z+w)+dj(z,u,d,w))
        +a(z)*b(z-w)*(square(A(z)+B(z-w))+da(z)+db(z-w))
        +b(z)*a(z+w)*(square(B(z)+A(z+w))+db(z)+da(z+w)))
    return v.upper(),abs(dv).upper(),(abs(m*xm)+abs(p*xp)).upper(),abs(d2).upper()


def central(z,u,d,w):
    V=1-weights(z,u,d,w)[0]
    h=2*w
    s=box(-3,3)*w
    K,A,C,D2=estimates(z+2*s,u-s,d,w)
    H=K*A
    E=K*(A*A+C*A+K*D2)
    L=(3*abs(V).upper()+1+K)*E+h.upper()*K*A**3+3*H*H
    if 4*(9*H*H+L)<7900000:return True
    b=square(V)
    return b>6*h*H and b*(b-6*h*H)+square(w)*(7900000-4*L)>0


def middle():
    count=[0]
    def visit(z,u,w,depth=0):
        if z+2*u<arb(".11898") or z+2*u>arb(".1225"): return
        if central(z,u,D,w):
            count[0]+=1
            return
        assert depth<32,(z,u,w)
        spans=[float(z.rad())*.06,float(u.rad()),float(w.rad())*4]
        index=spans.index(max(spans))
        a=[z,u,w]
        t=a[index]
        for x in [box(t.lower(),t.mid()),box(t.mid(),t.upper())]:
            a[index]=x
            visit(*a,depth+1)
    visit(Z,U,W)
    print('PASS middle boxes',count[0],flush=True)


def other():
    H=list(G)
    H[0]+=1
    x=box('.06','.06125')
    s=box('.448','.455')
    assert test(x,s,W,G,12,((0.,.00090001),(.01499999,.0625)),100) is None
    assert 1/red(x,s,W,H)-1>1
    print('PASS off-center ranges and constant terms')


def constants():
    n=arb(100000)
    w=1/n
    z=arb('1.38')
    # a03 lower angle
    q=(arb('1.73')*z*n/(n-2)+arb('.455')*arb.pi()**2/(2*z*z))/(n**(arb(2)/3))
    q+=(1+arb('.11')*arb.pi()**2/z**3)/n
    assert 2*(arb('.06')*arb('1.06')).sqrt()/arb('1.12')-q>arb('.448')
    # Coordinate and multiplier checks
    assert 2*arb('.06125')+11*w-2*arb('.0009')<arb('.121')
    assert arb('.0009')-arb('.0005')-13*w/2>arb('.00033')
    assert arb('.06125')+arb('4.5')*w<arb('.0625')
    assert (8-60*arb('.430')**2)*(1-arb('.46')**2)**3+12*8000000*w*w<0
    assert 13*8000000<4*30000000
    # Residual geometric comparison
    r=arb('.13')
    x,z=arb('.015'),arb('.121')
    assert (B+x+z)*x/((1+x+z-w)*(B+x-w))<r*r
    T=arb('.055')/r+r
    assert T<1
    assert sum(i*abs(c) for i,c in enumerate(G))<2000
    C=(arb('.455')+r)*2000*(1+r)**2/r**2*3/6
    assert C<50000
    assert 50000*arb('.78')**100*101000**2<100000
    assert arb('.78')*(arb(102)/101)**2<1
    print('PASS angle, multiplier and residual constants')


if __name__=='__main__':
    constants()
    other()
    middle()
    print('PASS 30000000/n^2 endpoint comparison')
