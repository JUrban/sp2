"""Uniform tilted graph bounds from one vector, by outward rounding."""
from flint import arb as R, ctx
if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec=128

def sine(w=82,h=28,u='0.35'):
    """An explicit vector on a tilted rectangle."""
    assert w%2==h%2==0
    v={}
    for z in range(-h//2+1,h//2):
        for x in range(-w//2-4*h,w//2+4*h):
            d=2*x+7*z
            if abs(d)<w:
                t=R.pi()*(w+d)/(2*w)
                v[x,z]=(t.sin()-R(u)*(2*t).sin())*(R.pi()*(h+2*z)/(2*h)).sin()
    return v

def H(x):
    return (1+x)*x.log1p()-x*x.log()

def A(x):
    return x*(1+x)

def check(n,v,a='0.1875',c='0.00155',b='0.0208',verbose=True):
    a,c,b=map(R,(a,c,b))
    m=R(n-5)
    assert n>=1000
    half=R(1)/2
    box=R(0,half)
    T=R(half/m,half/m)
    h=[(1/x).log1p() for x in (a,c,b)]
    h[-1]=-h[-1]
    U=H(a)+H(c)-H(b)
    D=A(a)-A(c)
    f=A(a).sqrt()*(A(a)-A(b))/((1+2*a)*D)
    g=A(c).sqrt()*(A(b)-A(c))/((1+2*c)*D)
    fg=[
        (f,[1/(a-b)+1/(1+a+b)+half/a+half/(1+a)-2/(1+2*a)-(1+2*a)/D,
            (1+2*c)/D,-1/(a-b)+1/(1+a+b)],
         [(1,a-b,(1,0,-1)),(1,1+a+b,(1,0,1)),(half,a,(1,0,0)),(half,1+a,(1,0,0))]),
        (g,[-(1+2*a)/D,
            -1/(b-c)+1/(1+b+c)+half/c+half/(1+c)-2/(1+2*c)+(1+2*c)/D,
            1/(b-c)+1/(1+b+c)],
         [(1,b-c,(0,-1,1)),(1,1+b+c,(0,1,1)),(half,c,(0,1,0)),(half,1+c,(0,1,0))])]
    norm=sum(r*r for r in v.values())
    assert norm>0
    lam=E=cost=q=R(0)
    B=[R(0)]*3
    K=b+T*(-1+box)
    assert K>0
    for (x,z),r in v.items():
        assert type(x)==type(z)==int and r>0
        I=a+T*(x-R(3)/2+box)
        J=c+T*(z-half+box)
        assert I>K>J>0 and 3*(I+J+T)<1+T
        W=(1+2*I)*(1+I)**2*(1+2*J)*(A(K)/(2*R.pi()*A(I)*A(J))).sqrt()
        W*=(1+I)*(1+J)/(1+K)
        W*=((1+1/K)/(12*m)).exp()
        cost+=r*(W.upper().sqrt())*((x*h[0]+z*h[1])/2).exp()
        for d,(val,grad,num) in enumerate(fg):
            if (x+1-d,z+d) not in v:continue
            w=2*r*v[x+1-d,z+d]*val/norm
            lam+=w
            X=x+(1-d)*half
            Z=z+d*half
            q+=w*(X*grad[0]+Z*grad[1])
            for i in range(3):B[i]+=w*grad[i]
            for power,L,(i,j,k) in num:
                u=(i*X+j*Z+(abs(i)+abs(j)+abs(k))*box)/L
                assert 1+u*T>0
                E+=w*power*(abs(u).upper()**2)/(2*(1+u*T).lower())
    assert 0<lam<1
    slope=U+(R(3)/5)*R(2).log()+((1-lam)/2).log()/2
    constant=-5*U-(3*h[0]+h[1])/2-h[2]+R(9)/(8*m*K.lower())+(cost**2/norm).log()
    rounding=sum(abs(y-(1+5*T)*z/(2*(1-lam))).upper() for y,z in zip(h,B))/2
    ray=-((1+5*T)*(q-E/m)).lower()/(2*(1-lam))
    radial=1+(R(n+2)/R('3.76')).log()-m.log()/2
    total=slope*n+constant+rounding+ray+radial
    if verbose:
        print(n,len(v))
        for key in ['lam','q','B','E','slope','constant','rounding','ray','radial','total']:
            print(key,locals()[key])
    assert slope+1/R(n+2)<R("-0.00188")
    return total
if __name__=='__main__':
    assert check(30000,sine())<R("-0.55")
