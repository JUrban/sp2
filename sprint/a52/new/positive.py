"""Independent integer positivity and curvature checks down to m >= 5*10^10."""
from spec import I,hull,log,log2,sq,half,upper,mod,pi,factors,d

m=I(5*10**10)
N=m*d
P=factors(m)
slack=I('.99')-2*sum(v for a,b,v in P)


def real(l,r,near=False,k=0):
    # Work directly in r. Use a second derivative enclosure about each center.
    x=hull(l,r)
    y=(l+r)/2
    z=(r-l)/2
    j=jp=f=I(0)
    for a,B,v in P:
        p=sq(x-a)
        f+=2*v*(B-p)/sq(B+p)
        if not near:
            t=sq(y-a)+B
            j+=v*log(t/(sq(half-a)+B))
            jp+=2*v*(y-a)/t
    if near:
        assert f>half
        return 1
    if j>mod(jp)*z+mod(f)*sq(z)/2:
        return 1
    assert k<30
    return real(l,y,False,k+1)+real(y,r,False,k+1)


def curvature(l=I(0),h=I(1),k=0):
    x=hull(l,h)
    t=1-x
    beta,V=I(1),I(2)
    for a,B,v in P:
        p=sq(x-a*t)
        b=B*sq(t)
        if not (p+b)>0: break
        w=sq(x)/(p+b)
        beta-=2*v*w*(p-b)/(p+b)
        V+=I('4.16')*v*w*w.sqrt()
    else:
        if I('.04')<beta<500 and V<5000*beta and V<5000*beta*beta.sqrt():
            return 1
    assert k<30
    y=(l+h)/2
    return curvature(l,y,k+1)+curvature(y,h,k+1)


def bounds(l,r):
    # Use p = x/(x-z*(1-x)), p'=-z/(x-z*(1-x))^2.
    # A'=4 Re(p*p'), B'=2 |p|^2 (|p|^2)'.
    x=hull(l,r)
    t=1-x
    m=(l+r)/2
    base=[]
    for a,B,v in P:
        y=x-a*t
        z=B*sq(t)
        w=sq(y)+z
        if not w>0:return None
        M=x/w
        dA=-4*M*(a*y*(sq(y)-3*z)-B*t*(3*sq(y)-z))/sq(w)
        dB=4*sq(M)*M*(-a*y+B*t)
        q=m-a*(1-m)
        b=B*sq(1-m)
        p=sq(m/(sq(q)+b))
        A=2*p*(sq(q)-b)
        F=p*sq(m)
        base.append((A,F,dA,dB,v))
    return base


def check(l,r,a,b,out):
    if out is None:return 0
    z=(a+b)/2 if a>0 else I(0)
    C=slack*(log(1-z)+z/(1-z)) if a>0 else I(0)
    T=-slack/(1-z)
    U=V=W=I(0)
    for A,F,dA,dB,v in out:
        if a>0:
            # Tangent at any positive number. Take an upper endpoint for speed.
            q=upper((1-z)**2+z*((1-z)*A+z*F))
            if q<I('1e-6'):q=I('1e-6')
            w=v/q
            C+=v*log(q)+w-v
        else:w=v
        T+=w*(A-2)
        U+=w*(1-A+F)
        V+=w*dA
        W+=w*dB
    # convexity of the modulus of affine functions
    correction=(r-l)/2*upper(hull(mod((1-a)*V+a*W),mod((1-b)*V+b*W)))
    if C+b*(T+b*U)>0:return 2
    if C+b*(T+correction+b*U)<0 and (not a>0 or C+a*(T+correction+a*U)<0):return 1
    return 0


def angular(l=I(0),r=I(1),a=I(0),b=I(1),k=0,out=None):
    if out is None:out=bounds(l,r)
    result=check(l,r,a,b,out)
    if result==1:return 1
    assert k<54,(l.display(),r.display(),a.display(),b.display())
    if result==2 or (out is not None and 35*(r-l)<b-a):
        t=(a+b)/2
        return angular(l,r,a,t,k+1,out)+angular(l,r,t,b,k+1,out)
    t=(l+r)/2
    return angular(l,t,a,b,k+1)+angular(t,r,a,b,k+1)


def saddle():
    assert 430**2<N and 1+151**2<152**2
    assert 1/(1-152*90/N.sqrt())**3 < I('1.15')
    assert 5000*I('1.15')<5600*I('1.04')
    z=5600/(6*N.sqrt())
    assert z*90<I('.3') and z*8**3<pi/2
    assert (-half-z).exp()*(1-sq(z)/2)>I('.6')
    assert I('.2')*8**2 > log(1000/(I('.2')*8))
    assert 90*I('.04').sqrt()>8
    assert I('.0025')*90**2>log(1000*I(500).sqrt()/(I('.0025')*90))
    assert I('.005')*N*log2>log(2000*I(500).sqrt()*N.sqrt()/(I('.005')*N-1))
    assert I('1.19')/(2*pi*I(500).sqrt())>I('.008')
    assert I('.008')*(2*pi).sqrt()/I(2).exp()>I('.001')
    alpha=d-1
    assert (1/(6*m*(1-alpha))).exp()/(1-sq(alpha)).sqrt()<1000


if __name__=='__main__':
    saddle()
    print("Saddle and reciprocal checks pass",flush=True)
    lo,hi=I('.498'),I('.502')
    print("Real cells",real(I(0),lo)+real(lo,hi,True)+real(hi,I(6)),flush=True)
    print("Curvature cells",curvature(),flush=True)
    print("Angular cells",angular(),flush=True)
