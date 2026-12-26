"""Effective multi-row witnesses. The only numerical dependency is python-flint."""
from fractions import Fraction
from math import comb,prod
from pathlib import Path
from flint import arb as R, ctx

if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec=192
ONE=R(1)
HALF=ONE/2
BOX=R(0,1)

def moments():
    # Longitudinal profile s times the degree 12 Bernstein polynomial with
    # these coefficients divided by 100000, supported in [0,1].
    c=[100000,99697,71995,23801,4608,5502,0,686,179,36,35,11,0]
    k=len(c)-1
    assert min(c)>=0 and max(c)==100000 and c[-1]==0
    a=[Fraction(0)]*(k+2)
    for i,ci in enumerate(c):
        for j in range(k-i+1):
            a[i+j+1]+=Fraction(ci*comb(k,i)*comb(k-i,j)*(-1)**j,100000)
    def sq(p,j=0):
        return sum(x*y/(1+i+l+j) for i,x in enumerate(p) for l,y in enumerate(p))
    t=sq(a,1)/sq(a)
    out=[sq(a),t,sq(a,2)/sq(a)-t*t,sq([x*i for i,x in enumerate(a)][1:])/sq(a)]
    out.append(sq([x*i*(i-1) for i,x in enumerate(a)][2:])/sq(a))
    return [R(z.numerator)/z.denominator for z in out]
I0,T0,V0,K0,K2=moments()

def H(a):
    return a.log1p()+a*(1/a).log1p()
def A(x):
    return x*(1+x)
def h(x):
    return (1/x).log1p()

def dim_prefactor(x,T,p,ambient):
    e=int(not ambient)
    q=2*p+1-e
    val=ONE
    for i,y in enumerate(x,1):
        m=q-1-2*i
        assert m>=0 and y>0
        if ambient:
            val*=(1+2*y)*(1+y)**m
        else:
            val*=(1+2*y/(1+(m+1)*T))*(1+y/(1+m*T))**m
        val*=(1+1/y).sqrt()
        for j,z in enumerate(x[i:],i+1):
            val*=1-z*(z+1+(q-2*j)*T)/((y+(j-i)*T)*(y+1+(q-i-j)*T))
    assert val>0
    return val.upper() if ambient else val.lower()

def data(params):
    a=params[::2]; b=params[1::2]
    h1=[h(x) for x in a]
    F=[A(x).sqrt()/(1+2*x)*prod(A(x)-A(y) for y in b)/
       prod(A(x)-A(y) for j,y in enumerate(a) if j!=i) for i,x in enumerate(a)]
    Z=1-2*sum(F)
    U=sum(map(H,a))-sum(map(H,b))
    return a,b,h1,F,Z,U

def check(n,rate,rows,L,widths,verbose=False):
    """Check all dimensions at least n via one averaged vector family."""
    assert type(n)==int and n>=10000
    a,b,u,F,Z,U=data([R(str(y)) for y in rows])
    assert 0<Z<1 and all(f>0 for f in F)
    p=len(a)
    assert len(b)==len(widths)==p-1
    d=[p-i-HALF for i in range(p)]
    f=[p-i-1 for i in range(p-1)]
    L=R(str(L))
    w=[None]+[R(str(y)) for y in widths]
    assert L>0 and all(y>1 for y in w[1:])
    tau=L*T0
    B=(L-tau).max(tau)
    B1=(B+sum(j*k for j,k in zip(u[1:],w[1:])))/u[0]
    bounds=[B1]+w[1:]
    var=[(ONE/3-2/R.pi()**2)*r**2 for r in w[1:]]
    var=[(L**2*V0+sum(j*j*k for j,k in zip(u[1:],var)))/u[0]**2]+var
    m=R(n-2*p-1)
    assert m>0
    T=(1+BOX)/(2*m)
    X=[x+((r+1)*BOX-y)*T for x,y,r in zip(a,d,bounds)]
    Y=[x+(BOX-y)*T for x,y in zip(b,f)]
    assert X[0]+(p-1)*T<1 and X[-1]>0
    assert all(X[i]>y>X[i+1] for i,y in enumerate(Y))

    # Dimension estimate.
    D0=-sum(j*k for j,k in zip(u,d))+sum(h(j)*k for j,k in zip(b,f))
    W=dim_prefactor(X,T,p,True)/dim_prefactor(Y,T,p,False)
    assert W>0
    W/= (2*R.pi()).sqrt()
    D1=sum(((1+1/y)/12+(q+1)**2/(2*A(y))).upper() for y,q in zip(Y,f))/m
    step=u[0]
    S=2/(1-(-step/2).exp())*(-1+step/(2*(step/2).expm1())).exp()/(I0*L**3).sqrt()
    S*=prod(1/(x.sqrt()*(R.pi()/(4*x)).sin()) for x in w[1:])
    logcost=-(2*p+1)*U+tau+D0+D1+(step*S*S*W).log()-m.log()/2

    # Rayleigh estimate.
    kinetic=linear=quadratic=R(0)
    for i,x in enumerate(a):
        e=u[i]**2*K0/(2*L**2)
        ei=e+(R.pi()**2/(8*w[i]**2) if i else 0)
        kinetic+=ei*F[i]/Z
        if i==0:
            g=HALF/x+HALF/(1+x)-2/(1+2*x)
            g+=sum(1/(x-y)+1/(1+x+y) for y in b)
            g-=sum(1/(x-y)+1/(1+x+y) for y in a[1:])
        else:
            g=-1/(a[0]-x)-1/(1+a[0]+x)
        linear+=abs(g)*(B+u[i]/2)*e/u[0]*F[i]/Z
        def penalty(q,r):
            assert q>r/m
            return 1/(2*q*(q-r/m))
        r=bounds[i]+1
        z=(penalty(x,r)+penalty(1+x,r))*(var[i]+HALF)/2
        for y in b:
            z+=(penalty(abs(x-y),r+1)+penalty(1+x+y,r+1))*(var[i]+3*HALF/2)
        quadratic+=z*F[i]/Z
    E=U+R(str(rate))*R(2).log()+(Z/2).log()/2+kinetic
    logradial=1+(R(n+2)/R('3.76')).log()
    score=n*E+logcost+n/m*(linear+quadratic/m)+logradial
    slope=E+1/R(n+2)
    if verbose:
        print(n,p,rate,"score",score,"slope",slope)
        print("log cost, radial, kinetic, linear, quadratic, mean", [float(t) for t in
              [logcost,logradial,kinetic*n,linear*n/m,quadratic*n/m**2,tau]])
    return score,slope

cases=[
    (8425000,4,'.6043',1685,[526,135,18]),
    (240650000,6,'.60439',5144,[3547,1326,425,102,13]),
    (20100000000,9,'.6044',22470,[37788,17229,7837,3211,1148,349,82,10]),
    (868000000000,9,'.6044005',78806,[248210,113168,51500,21097,7545,2293,543,76]),
    (32400000000000,9,'.60440054',263338,[1515747,691469,314627,128845,46098,14014,3324,469])
]
def read_rows():
    lines=Path(__file__).with_name("rows.txt").read_text().splitlines()
    return {int(t[0]):t[1:] for t in map(str.split,lines)}
if __name__=="__main__":
    rows=read_rows()
    for n,p,rate,L,widths in cases:
        score,slope=check(n,rate,rows[p],L,widths,True)
        assert score<R("-.05") and slope<0
