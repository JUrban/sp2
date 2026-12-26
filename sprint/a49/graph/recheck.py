"""Reproduce the Airy-profile and mixed graph inequalities independently.

The only a57 input is the list of decimal parameters in rows.txt. The
nine cases below are transcribed so the audit is stable across file changes.
"""
from pathlib import Path
from math import comb, prod
from fractions import Fraction
from intervals import asbox as R,interval,PI,LOG2,log,sin,sqrt,cube_root


def moments():
    raw=[100000,99697,71995,23801,4608,5502,0,686,179,36,35,11,0]
    assert raw[-1]==0 and max(raw)<=100000 and min(raw)>=0 and raw[0]>0
    # Express the profile itself in degree 13 Bernstein form.
    c=[Fraction(0)]+[Fraction(j*a,13*100000) for j,a in enumerate(raw,1)]
    def derivative(v):
        return [(len(v)-1)*(y-x) for x,y in zip(v,v[1:])]
    def moment(v,k=0):
        d=len(v)-1
        return sum(x*y*comb(d,i)*comb(d,j)/comb(2*d+k,i+j+k)
                   for i,x in enumerate(v) for j,y in enumerate(v))/(2*d+k+1)
    I=moment(c)
    t=moment(c,1)/I
    dc=derivative(c)
    return list(map(R,[I,t,moment(c,2)/I-t*t,moment(dc)/I,moment(derivative(dc))/I]))


I,mean,var,K,L2=moments()
assert all(x>0 for x in (I,mean,var,K,L2)) and mean<R("0.5")
hal=R("0.5")
pi2=PI**2


def A(x):
    return x*(1+x)


def entropy(x):
    return (1+x)*log(1+x)-x*log(x)


def slope(x):
    return log((1+x)/x)


def log_dim(z,l,T,ambient):
    # Weyl correction and harmonic prefactor in logarithmic form.
    total=R(0)
    for i,x in enumerate(z,1):
        assert x>0
        k=l-2*i-1
        assert k>=0
        total+=log((x+1)/x)/2
        if ambient:
            total+=log(1+2*x)+k*log(1+x)
        else:
            total+=log(1+2*x/(1+(k+1)*T))+k*log(1+x/(1+k*T))
        for j,y in enumerate(z[i:],i+1):
            # The Weyl product is 1 minus a positive quotient.
            numerator=y*(1+y+(l-2*j)*T)
            denominator=(x+(j-i)*T)*(x+1+(l-i-j)*T)
            total+=log(1-numerator/denominator)
    return total


SINGLE=[
 (8425000,4,"0.6043",1685,[526,135,18]),
 (240650000,6,"0.60439",5144,[3547,1326,425,102,13]),
 (20100000000,9,"0.6044",22470,[37788,17229,7837,3211,1148,349,82,10]),
 (868000000000,9,"0.6044005",78806,[248210,113168,51500,21097,7545,2293,543,76]),
 (32400000000000,9,"0.60440054",263338,[1515747,691469,314627,128845,46098,14014,3324,469])
]
MIXED=[
 (239000000,*SINGLE[1][1:],[1,380,144,44,9],[293,111,34,7]),
 (20000000000,*SINGLE[2][1:],[1,4334,2124,981,402,140,39,7],[3337,1635,755,309,108,30,5]),
 (866000000000,*SINGLE[3][1:],[1,28930,14201,6555,2680,938,266,53],[22276,10934,5047,2064,722,205,41]),
 (32340000000000,*SINGLE[4][1:],[1,178126,87485,40353,16477,5759,1636,332],[137157,67363,31072,12688,4434,1260,256])
]

source=Path(__file__).parents[2]/"a57"
rows={int(line[0]):list(map(R,line[1:])) for line in
      map(str.split,(source/"rows.txt").read_text().splitlines())}


def verify(n,p,rate,L,widths,radii=None,halfwidths=None,custom=None,scaled=False):
    assert type(n) is int and n>=1000 and n>=2*p+4
    mixed=radii is not None
    if mixed:
        assert n>=10000
    a,b=(custom or rows[p])[::2],(custom or rows[p])[1::2]
    assert len(a)==p and len(b)==len(widths)==p-1
    assert all(a[j]>b[j]>a[j+1] for j in range(p-1)) and a[-1]>0
    w=[R(z) for z in widths]
    L=R(L)
    assert L>0 and all(z>1 for z in w)
    m=n-2*p-1
    T=interval(0,R(1)/m)
    u=list(map(slope,a))
    h=list(map(slope,b))
    d=[R(p-i)-hal for i in range(p)]
    f=[R(p-j-1) for j in range(p-1)]
    U=sum(map(entropy,a))-sum(map(entropy,b))
    F=[sqrt(A(x))/(1+2*x)*prod(A(x)-A(y) for y in b)/
       prod(A(x)-A(y) for j,y in enumerate(a) if j!=i) for i,x in enumerate(a)]
    Z=1-2*sum(F)
    assert 0<Z<1 and min(F,key=lambda r:r.lo)>0
    tau=L*mean
    B=L-tau
    radius=[(B+sum(j*k for j,k in zip(u[1:],w)))/u[0]+1]+[y+1 for y in w]
    transverse=[(pi2-6)*y*y/(3*pi2) for y in w]
    variance=[(var*L**2+sum(x*x*y for x,y in zip(u[1:],transverse)))/u[0]**2]+transverse
    theta=[R(0)]+[PI/(2*y) for y in w]
    D0=sum(j*k for j,k in zip(f,h))-sum(j*k for j,k in zip(d,u))
    N=[R(1)]*(p-1)
    tilt=drift=gain=R(0)
    if mixed:
        assert len(radii)==len(halfwidths)+1==p-1
        assert all(type(k) is int and k>=0 for k in halfwidths)
        assert all(r>k for k,r in zip([hal]+halfwidths,radii))
        P=[[(-1-2*y)/(2*(A(x)-A(y))) for y in b] for x in a]
        grad=[2*sum(v*r for v,r in zip(F,c)) for c in zip(*P)]
        assert all(v<0 for v in grad)
        C=[v/grad[0] for v in grad[1:]]
        def augment(first,v):
            y=[k+hal for k in v]
            return [first+sum(c*z for c,z in zip(C,y))]+y
        N=augment(hal,halfwidths)
        D=augment(R(radii[0]),radii[1:])
        tilt=-grad[0]*radii[0]
        drift=h[0]/2+sum(abs(x-c*h[0])*z for x,c,z in zip(h[1:],C,N[1:]))
        factor=(1-(hal/radii[0])**2)**2
        for r,k in zip(radii[1:],halfwidths):
            factor*=(2*k+1)*(1-R(k*(k+1))/(3*r*r))**2
        gain=log(factor)

    def range_bound(y,j,r):
        return y+T*interval(-r-j,r-j)
    X=list(map(range_bound,a,d,radius))
    Y=list(map(range_bound,b,f,N))
    assert X[-1]>0 and all(X[i]>y>X[i+1] for i,y in enumerate(Y))
    assert X[0]+(p-1)*T<1
    logW=log_dim(X,2*p+1,T,True)-log_dim(Y,2*p,T,False)-log(2*PI)/2
    D1=sum((1+1/y)/12+(j+r)**2/(2*A(y)) for j,r,y in zip(f,N,Y))/m
    step=u[0]
    # exp(u_1/2) is algebraic. Sum the lattice bound in log form.
    root=sqrt(1+1/a[0])
    logS=(LOG2-1+step/(2*(root-1))-log(1-1/root)-
          (log(I)+3*log(L))/2-sum(log(z)/2+log(sin(t/2)) for z,t in zip(w,theta[1:])))
    cost=logW+D0+D1+drift+tau+log(step)+2*logS-log(m)/2-gain-(2*p+1)*U

    kinetic=R(0)
    angle=tilt
    for i,x in enumerate(a):
        e=K*(u[i]/L)**2/2
        kinetic+=F[i]*(e+theta[i]**2/2)
        if i:
            g=(1+2*a[0])/(A(x)-A(a[0]))
        else:
            g=(1+2*x)*(1/(2*A(x))+sum(1/(A(x)-A(y)) for y in b)
                          -sum(1/(A(x)-A(y)) for y in a[1:]))-2/(1+2*x)
        lin=abs(g)*e*(B+u[i]/2)/u[0]
        v=variance[i]+hal
        r=radius[i]
        def pen(t,s):
            assert m*t>s
            return m/(2*t*(m*t-s))
        quad=v*(pen(x,r)+pen(1+x,r))/2
        op1=op2=R(0)
        for j,y in enumerate(b):
            for t in (abs(x-y),1+x+y):
                if not mixed:
                    quad+=(v+hal/2)*pen(t,r+1)
                    continue
                quad+=v*pen(t,r)
                t1=t-r/m
                t2=t1-D[j]/m
                assert t2>0
                op1+=D[j]/t2
                op2+=D[j]/t1*(sqrt(v)/t+D[j]/(2*t2))
        if mixed:
            quad+=op2+op1**2/16
            regular=(u[i]/L)**2*sqrt(L2)+2*theta[i]*(u[i]/L)*sqrt(K)+theta[i]**2
            lin+=2*regular*sum(abs(c)*z for c,z in zip(P[i],D))
        angle+=F[i]*(lin+quad/m)
    E=U+R(rate)*LOG2+(log(Z)-LOG2)/2+kinetic/Z
    radial=1+log(n+2)-log("3.76")
    if mixed:
        assert 9**1000*10**40<10**1000
        radial=1+log(n+2)-LOG2-log(1-R("1e-40"))
    score=n*E+cost+radial+n*angle/(m*Z)
    if scaled:
        assert rate==0
        assert all(r.lo-10**62>=2*(j.hi-10**62) for j,r in zip(d,radius))
        base=U+(log(Z)-LOG2)/2
        airy=tau+n*K*sum(y*x**2 for x,y in zip(u,F))/(2*L**2*Z)
        B=score-n*base-airy
        D=R(p-2)/2
        if mixed:
            assert all(y.lo>=2*j.hi for j,y in zip(f,N))
            base+=(drift-h[0]/2)/n
            def phi(t):
                assert 0<t<1
                return 2*t*(1-t*t/3)**2
            for r,k in zip(radii[1:],halfwidths):
                assert k>=1
                nominal=(2*k+1)*(1-R(k*(k+1))/(3*r*r))**2
                endpoints=[phi((k+eps)/r) for eps in (hal,-hal)]
                B+=log(nominal/(r*min(endpoints,key=lambda a:a.lo)))
            D=R(0)
        return -base/LOG2,airy/cube_root(n),B,D
    return score,E+R(1)/(n+2),gain


if __name__=="__main__":
    print("Profile moments",I,mean,var,K,L2)
    for mode,cases in [("single",SINGLE),("mixed",MIXED)]:
        for case in cases:
            score,derivative,gain=verify(*case)
            print(mode,case[0],case[2],"score enclosure",score,"slope",derivative,"gain",gain,flush=True)
            assert score<R("-.05") and derivative<0
