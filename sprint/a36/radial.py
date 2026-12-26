"""Annular logarithmic transfer with a Fourier derivative remainder."""
from math import factorial
from flint import arb_series as series, arb as A, ctx
from kernels import setup
from lower import fast_sum as sumsq
if not __debug__: raise RuntimeError("Enable assertions")


def shape(n,s,T,M,L,mass,p):
    # Bound |psi(t)-1| by ell |g| + H g^2
    N=n-1
    c=(1-s)/N
    tmax=s+c*4
    u0=(1-s*s).sqrt()
    u=(1-tmax*tmax).sqrt()
    omega=c/u
    width=omega*T*(T/N).exp()
    ctx.cap=M+1
    z=series([0,1])
    b=series([p[j] for j in range(M+1)])
    f=b(s*(z.cos()-1)-u0*z.sin())*(u0*z.cos()+s*z.sin())**(n-2)
    assert f[0]>0
    deg=2*L+n-2
    c_n=(A(n)/2).gamma()/((A(n-1)/2).gamma()*A.pi().sqrt())
    rem=(2*deg+1)*mass/(A.pi()*c_n*f[0])*(width*deg)**(M+1)/factorial(M+1)
    H=sum(abs(f[j]/f[0])*width**(j-2) for j in range(2,M+1))+rem/width**2
    return (1+abs(f[1]/f[0])*u0)*omega/u, H*omega**2*u0/u

def moments(x):
    w=tail=(-x).exp()
    m=[]
    for j in range(1,10):
        w=w*x/j
        tail+=w
        if j>=3: m.append((1-tail)*(factorial(j)//6))
    return m

def cube(m,v):
    return m[3]-3*v*m[2]+3*v**2*m[1]-v**3*m[0]

def check(n,s,T,D,ell,H):
    assert 4<T and 0<D<4 and 0<s<1
    N=n-1
    c=(1-s)/N
    h=T/N
    E=h.exp()
    Q=h.cosh()/(2*(1-s)*N)
    assert (2*h).cosh()-(1-s)*((2*T-D)/N).exp()<s
    assert h.cosh()-(1-s)*((T-D)/N).exp()<s
    assert Q*T<1 and 0<s-c*T*E and s+4*c<1
    m=moments(T)
    m2,m4,m6=m[2]/5,3*m[4]/35,m[6]/21
    def test(v):
        sq=E**2*(m[2]-2*v*m[1]+v*v*m[0])+2*D*Q*m2+Q**2*m4
        cu=E**3*(cube(m,v)-2*cube(moments(v),v))+3*D**2*Q*m2+3*D*Q**2*m4+Q**3*m6
        return v*m[0]-m[1]+Q*m2+ell*sq+H*cu
    return test(A(0)).max(test(D))

def bound(n,k,s,ranges,M=30,T='11',prec=None,profile=False):
    ctx.prec=prec or (256+10*k)
    s,T=A(str(s)),A(T)
    coeff,rank,cost,mass=setup(n,k,s,ranges)
    p=sumsq(n,k,s,coeff,M)
    ell,H=shape(n,s,T,M,max(i+j for i,j in coeff),mass,p)
    a,b=1,40000
    while b-a>1:
        m=(a+b)//2
        if check(n,s,T,A(m)/10000,ell,H)<0: a=m
        else: b=m
    D=A(a)/10000
    assert check(n,s,T,D,ell,H)<0
    base=(1-s)*cost/rank*((1-s)/2)**(A(n)/2)
    t=T*n/(n-1)
    ratio=2*(-D*n/(2*(n-1))).exp()/(1-(1+t)*(-t).exp())**2
    if profile: print('ell,H,D,ratio',float(ell),float(H),float(D),float(ratio),flush=True)
    return base*ratio

if __name__=='__main__':
    from sweep import candidate,loadtable
    import sys,time
    n,k,L,M=map(int,sys.argv[1:])
    rate,(_,_,s,ranges)=candidate(n,k,L)
    print(n,k,s,ranges,flush=True)
    start=time.perf_counter()
    score=bound(n,k,s,ranges,M,profile=True)
    print('time, log vs a06',time.perf_counter()-start,float(score.log())-loadtable()[n])
