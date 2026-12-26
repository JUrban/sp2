"""Independent Legendre integration and piecewise quadratic enclosure of both parameters."""
from params import *
from math import factorial
from flint import acb_mat as Mat
from fractions import Fraction as R

degree=50
def legendre(n,x):
    last,now=Q(1),x
    for i in range(2,n+1):
        last,now=now,((2*i-1)*x*now-(i-1)*last)/i
    return now,last

def rule():
    ctx.prec=256
    result=[]
    prev=Q(-1)
    for i in reversed(range(degree)):
        seed=Q.legendre_p_root(degree,i)
        lo,hi=(seed-Q("1e-40")).lower(),(seed+Q("1e-40")).upper()
        assert prev<lo<hi<1
        assert legendre(degree,lo)[0]*legendre(degree,hi)[0]<0
        x=lo.union(hi)
        weight=2*(1-x*x)/(degree*legendre(degree,x)[1])**2
        assert weight>0
        result.append((x,weight))
        prev=hi
    assert 2 in sum(w for _,w in result)
    ctx.prec=144
    return result

def mesh():
    l=R(13,8)
    y=R(9,2)
    d=R(1,500)
    grid=[(l-32*d)*i/29 for i in range(29)]
    grid+=[l-d*2**i for i in reversed(range(6))]
    grid+=[l]+[l+d*2**i for i in range(6)]
    grid+=[l+32*d+(y-l-32*d)*i/50 for i in range(1,51)]
    def val(a):return Q(a.numerator)/a.denominator
    assert len(grid)==92 and grid[0]==0 and grid[-1]==y
    for a,b1 in zip(grid,grid[1:]):
        assert 0<b1-a<R(6,100)
        assert max(0,a-l,l-b1)**2+d*d>=(b1-a)**2
        yield val((a+b1)/2),val((b1-a)/2)

def coefficients():
    csc=[Q(1)]
    tan=[Q(1)]
    for j in range(1,7):
        csc.append(-sum(csc[j-i]*(-pi*pi)**i/factorial(2*i+1) for i in range(1,j+1)))
        tan.append((-T*T)**j/factorial(2*j+1)
             -sum(tan[j-i]*(-T*T)**i/factorial(2*i) for i in range(1,j+1)))
    terms=[csc[i//2]/i-tan[i//2] for i in range(1,14)]
    assert terms[0]==0 and 0 in terms[1] and 0 in terms[2]+chi/3
    return terms[2:]

power=coefficients()
def sample(y):
    # Imaginary tilt and exact p*Z via tanh. Joint Taylor series for D-p*Z.
    x=rho*y
    sf=(pi*x).sinh()/H
    h=(1+sf*sf).sqrt()
    a=h/sf
    u0=(c/H)*(sf/(1+h)+sum(d*(1/(a+B)+1/(a-B)) for B,d in poles))
    z=C(e,y)
    s=(L*L+z*z).sqrt()
    V=chi/6*(s**3-z**3-3*L*L*z/2-L**3)
    W=(-x*x).exp()*P(z/(s+L))*((1+r)*L/(s+r*L))**2
    v=C(0,-x)
    coeff=C(0)
    for t in reversed(power):
        coeff=coeff*v+t
    q=Q(".8")
    assert x>0 and x<Q(".008")
    rem=(11*q/14+12*p)*(x/q)**14/(1-x/q)
    err=Q(0,rem.upper())
    A=(v**3*coeff+C(0,u0)+C(err,err))/rho**3+V-C(0,lam*y)+f0
    factor=(T*x).tanh()/(T*x)
    B=C(1-factor,x*factor)/rho
    return W,A,B

def quadrature():
    leg=rule()
    vals=[]
    for mid,width in mesh():
        for root,wt in leg:
            W,A,B=sample(mid+width*root)
            vals.append((norm*width*wt*W,A,B))
    assert len(vals)==4550
    print("Legendre nodes",len(vals),flush=True)
    return vals

def bernstein(row):
    # Control coefficients including all common endpoints.
    return [v if i%2==0 else 2*v-(row[i-1]+row[i+1])/2 for i,v in enumerate(row)]

def count(third,step,budget):
    n=1
    while not third*(step/n)**3/(72*Q(3).sqrt())<budget: n+=1
    return n

def band(vals,lo,hi,t,budget):
    q=rho*t
    d=(1-t*b).log()+t*b
    assert t==0 or M1*d/rho**3+lo*q>0
    terms=[(W,A-d/rho**3,B-q) for W,A,B in vals]
    M=M0.union(M1)
    J=lo.union(hi)
    g=[abs(W)*(M*A.real+J*B.real).upper().exp() for W,A,B in terms]
    Dm=sum(w*abs(a)**3 for w,(_,a,_) in zip(g,terms))
    Dj=sum(w*abs(b1)**3 for w,(_,_,b1) in zip(g,terms))
    nm=count(Dm,M1-M0,budget/2)
    nj=count(Dj,hi-lo,budget*2/5)
    loss=(Dm*((M1-M0)/nm)**3+Q("1.25")*Dj*((hi-lo)/nj)**3)/(72*Q(3).sqrt())
    assert loss<budget
    print("Band",lo.str(6),hi.str(6),nm,nj,"loss",loss.str(6),flush=True)
    # First factor weighted on J, second factor on M.
    mgrid=[M0+(M1-M0)*i/(2*nm) for i in range(2*nm+1)]
    Ms=Mat(len(terms),len(mgrid),[(m*A).exp() for _,A,_ in terms for m in mgrid])
    table=[]
    for start in range(0,2*nj+1,36):
        jgrid=[lo+(hi-lo)*i/(2*nj) for i in range(start,min(2*nj+1,start+36))]
        Js=Mat(len(jgrid),len(terms),[W*(j*B).exp() for j in jgrid for W,_,B in terms])
        F=Js*Ms
        table.extend(bernstein([F[j,i].real for i in range(len(mgrid))]) for j in range(len(jgrid)))
    peak=max(v.upper() for column in zip(*table) for v in bernstein(column))
    print("Control bound",peak.str(9),"including interpolation",(peak+loss).str(9),flush=True)
    return peak+loss

bands=[
("-.0281","-.013",0,".003"),
("-.013","64",0,".025"),
("64","115",0,".29"),
("115","175",0,".34"),
("175","235",0,".40"),
("235","265",22,".016"),
("265","330",22,".016"),
("330","437",22,".014")]

if __name__=="__main__":
    assert -M1*gamma>Q("-.0281") and 36*M1<437
    vals=quadrature()
    bound={0:Q(0),22:Q(0)}
    for lo,hi,t,goal in bands:
        score=band(vals,Q(lo),Q(hi),t,Q(goal))
        bound[t]=max(bound[t],score.upper())
    print("Two masses",bound[0].str(10),bound[22].str(10))
    assert bound[0]<Q(".755") and bound[22]<Q(".02")
