"""Finite cube-root estimates by weighted overlaps. Proof in README.md."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from check import A,H,h,R,data,ctx,read_rows,ONE,HALF,BOX,I0,T0,V0,K0,K2
from flint import arb_poly as Poly, fmpq as Q, fmpq_poly as QPoly
from math import comb, factorial
from functools import lru_cache
from ramp import Ramp

if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec=220
pi=R.pi()
zero=R(0)
goal=((2*pi).log()-1)/2
facts=[factorial(k) for k in range(80)]

def profile():
    c=[100000,99697,71995,23801,4608,5502,0,686,179,36,35,11,0]
    x=QPoly([0,1])
    return sum(Q(y*comb(12,j),100000)*x**(j+1)*(1-x)**(12-j)
               for j,y in enumerate(c))
P=profile()

def center_product():
    # Coefficient in q^l of P(u-q)P(u+q).
    def terms(j):
        return QPoly([P[i]*comb(i,j) for i in range(j,len(P))])
    out=[]
    for l in range(0,2*len(P)-1,2):
        out.append((l,sum((-1)**j*terms(j)*terms(l-j)
                          for j in range(max(0,l-len(P)+1),min(l+1,len(P))))))
    return out

pairs=center_product()
QX=QPoly([0,1])
I=(P*P).integral()(1)
T=(QX*P*P).integral()(1)/I
assert R(I).overlaps(I0) and R(T).overlaps(T0)

@lru_cache(None)
def longitudinal(k):
    # Polynomial in q for the kth centered moment of the longitudinal overlap.
    out=QPoly()
    for l,c in pairs:
        f=(c*(T-QX)**k).integral()
        out+=QX**l*(f(1-QX)-f)
    return Poly([R(x/I) for x in out.coeffs()])

def trig(b,maxk):
    """Integral of y^k(cos(pi*y)-cos(pi*b)) over 0..b."""
    C=(pi*b).cos(); S=(pi*b).sin()
    z=[S/pi,b*S/pi+(C-1)/pi**2]
    for k in range(2,maxk+1):
        z.append(b**k*S/pi+k*b**(k-1)*C/pi**2-k*(k-1)*z[-2]/pi**2)
    return [t-C*b**(i+1)/(i+1) for i,t in enumerate(z[:maxk+1])]

@lru_cache(None)
def beta(r,j):
    # Integral of |y|^j (1-y^2)^r over [-1,1]
    return (beta(r-1,j)*2*r/(2*r+j+1) if r else ONE*2/(j+1))

@lru_cache(None)
def moments_poly(r,maxk):
    I=beta(2*r,0)
    return [[comb(r,k)*beta(r+k,j)/I for k in range(r+1)] for j in range(maxk+1)]

def poly_trans(r,b,maxk):
    # h=1-b, use (b^2-y^2)^r * (b^2-y^2+4h)^r.
    co=moments_poly(r,maxk)
    v=[b**(2*r+2*k+1)*(4-4*b)**(r-k) for k in range(r+1)]
    return [b**j*sum(t*m for t,m in zip(v,row)) for j,row in enumerate(co)]

def overlap(w,maxk,r):
    # Monotone as a function of endpoint b.
    b=1-HALF/w
    assert 0<b<1
    fn=lambda b: poly_trans(r,b,maxk) if r else trig(b,maxk)
    return [x.union(y) for x,y in zip(fn(b.lower()),fn(b.upper()))]

@lru_cache(None)
def base_overlap(k,r):
    return [beta(2*r,j)/beta(2*r,0) for j in range(k+1)] if r else trig(ONE,k)

def root_lower(z,r):
    assert r>0 and r%2==0
    co=[ONE]
    for j in range(1,r):
        co.append(co[-1]*(HALF+1-j)/j)
    co.append(-sum((-1)**j*t for j,t in enumerate(co)))
    return Poly([c/z**i for i,c in enumerate(co)])

def denom(a,i,degree=3):
    """Reciprocal product through odd total degree via complete homogeneous sums."""
    p=len(a)
    out={(0,)*p:ONE}
    def add(terms):
        for d in range(degree):
            for powers,z in list(out.items()):
                if sum(powers)!=d:continue
                for l,q in terms:
                    nxt=tuple(r+(l==j) for j,r in enumerate(powers))
                    out[nxt]=out.get(nxt,zero)-z*q
    x=a[i]
    add([(i,2/(1+2*x))])
    for j,y in enumerate(a):
        if i!=j:
            add([(i,1/(x-y)),(j,-1/(x-y))])
            add([(i,1/(1+x+y)),(j,1/(1+x+y))])
    return out

def poly_edge(a,b,i,m,active,deg=8):
    x=a[i]
    num=root_lower(1+x,4)
    if not active:num*=root_lower(x,deg)
    for j,y in enumerate(b):
        err=-ONE/(4*m*m) if i<=j else zero
        num*=1+Poly([err,1+2*x,ONE])*(1/(A(x)-A(y)))
    d=denom(a,i)
    group={}
    for z,c in d.items():
        key=z[:i]+(0,)+z[i+1:]
        if key not in group:group[key]=[zero]*4
        group[key][z[i]]=c
    return {z:num*Poly(t) for z,t in group.items()}

class Last:
    def __init__(self,x,proposal):
        self.x=x
        J,center,power=proposal
        center=R(str(center))
        power=R(str(power))
        assert x>0 and center>0 and type(J)==int and J>0
        self.J=J
        self.w=(J+HALF-x).max(x-HALF)
        F=[(center**k/R(factorial(k)))**(power/2) for k in range(J+1)]
        norm=sum(a*a for a in F).sqrt()
        self.v=[a/norm for a in F]
        self.pairs=[a*b*((k+1)/x).sqrt() for k,(a,b) in enumerate(zip(self.v,self.v[1:]))]

    @lru_cache(40)
    def overlap(self,n,active):
        co=self.pairs if active else [t*t for t in self.v]
        z=[(j+(ONE if active else HALF)-self.x)/self.w for j in range(len(co))]
        return [sum(c*y**k for c,y in zip(co,z)) for k in range(n+1)]

    def cost(self,m,c,scale):
        # x=m a_p, last ordinate has unshifted integer j and centered length j+1/2.
        s=[zero]*5
        for j,t in enumerate(self.v):
            y=j+HALF
            shift=y-self.x
            delta=-shift**2/(2*m*A((self.x+shift/3)/m))
            delta+=y*(y.log()-1)+(2*pi).log()/2-R(factorial(j)).log()
            y=t*((c*shift+delta)/2).exp()
            for k in range(5):s[k]+=y*(scale*shift)**k/facts[k]
        return zero,Poly(s)

class Moment:
    def __init__(self,a,b,u,m,L,w,i,degree,shape,last,ramp):
        self.i=i
        self.p=len(a)
        self.m=m
        self.u=u
        self.L=L
        self.w=w
        self.bound=((1-T0)*L+sum(r*s for r,s in zip(u[1:],w[1:])))/u[0]
        self.len=degree+5
        self.maxpow=degree if i==0 else 3
        self.q=u[i]/(2*L)
        assert 0<self.q<HALF and T0<HALF
        raw=[longitudinal(k)(self.q) for k in range(self.maxpow+1)]
        vals,self.change=ramp.moments(i,raw)
        self.long=Poly([t*(L/(u[0]*m))**k/facts[k] for k,t in enumerate(vals)])
        self.base={j:base_overlap(self.len,shape[j]) for j in range(1,len(a))}
        self.fact={}
        self.other={}
        self.shifts={}
        self.discrete=self.p-1 if last else -1
        if last:self.base[self.discrete]=last.overlap(self.len,False)
        if i==self.discrete:
            self.trans=last.overlap(self.len,True)
        elif i:
            self.trans=overlap(w[i],self.len,shape[i])
        else:
            self.trans=[ONE]

    def product(self,z):
        # Exponential moment generating function for x1 excluding active transverse variable.
        if z in self.other:return self.other[z]
        C=self.long
        for j in range(1,self.p):
            if j==self.i:continue
            key=(j,z[j])
            if key not in self.fact:
                sc=self.w[j]/self.m
                self.fact[key]=Poly([self.base[j][k+z[j]]*sc**z[j]*
                                      (-self.u[j]/self.u[0]*sc)**k/facts[k]
                                      if (k+z[j])%2==0 or j==self.discrete else zero
                                      for k in range(self.maxpow+1)])
            C=(C*self.fact[key]).truncate(self.maxpow+1)
        self.other[z]=C
        return C

    def shift(self,r,k):
        """E[(x_i/m)^r ((x_i+eta_i)/m)^k] with the active overlap."""
        key=(r,k)
        if key in self.shifts:return self.shifts[key]
        i=self.i
        w=self.w[i]
        if i==self.discrete:return self.trans[r+k]*(w/self.m)**(r+k)
        val=self.trans[r+k] if (r+k)%2==0 else zero
        for j in range(2,k+1):
            t=r+k-j
            if j%2==0 and t%2==0:
                coeff=(1+BOX)/8
            else:
                coeff=BOX/8
            val+=comb(k,j)*w**(-j)*self.trans[t]*coeff
        self.shifts[key]=val*(w/self.m)**(r+k)
        return self.shifts[key]

    def term(self,z,k):
        i=self.i
        mg=self.product(z)
        if i==0:
            res=mg[k]*facts[k]
            if k>=2:
                # The first conditional moment of eta vanishes. Higher moments have
                # absolute value at most 1/4, also conditionally at every midpoint.
                rs=self.bound
                rem=sum(comb(k,j)*rs**(k-j) for j in range(2,k+1))/(4*self.m**k)
                for j in range(1,self.p):
                    if z[j]:rem*= (self.w[j]/self.m)**z[j]
                res+=BOX*rem.upper()
            return res
        else:
            return sum(comb(z[0],r)*mg[z[0]-r]*facts[z[0]-r]*
                       (-self.u[i]/self.u[0])**r*self.shift(r,k) for r in range(z[0]+1))

def angular(a,b,u,F,Z,m,L,w,shape,last,ramp,verbose=False):
    correction=R(0)
    for i,x in enumerate(a):
        polys=poly_edge(a,b,i,m,last and i==len(a)-1)
        deg=max(len(t) for t in polys.values())
        v=Moment(a,b,u,m,L,w,i,deg,shape,last,ramp)
        # Separate 1-c*q^2 in the longitudinal overlap.
        poly=longitudinal(0)
        assert poly[0]==1 and poly[1]==0 and poly[2].overlaps(-2*K0)
        q=v.q
        leading=2*K0*q*q
        rest=Poly(poly.coeffs()[3:])(q)*q**3+v.change
        c0=polys[(0,)*len(a)][0]
        mass_error=(c0*v.trans[0]-1)*(1-leading)+rest*c0*v.trans[0]
        nonzero=sum(co*v.term(z,k)
                    for z,t in polys.items() for k,co in enumerate(t.coeffs()) if sum(z)+k)
        if verbose:print("edge",i,"rest",float(-rest*m*F[i]/Z),"mass",float(-mass_error*m*F[i]/Z),
                         "movement",-nonzero*m*F[i]/Z)
        correction-=m*(mass_error+nonzero)*F[i]/Z
    return correction

def pref(a,stab=False):
    val=ONE
    for i,x in enumerate(a):
        val*=1+2*x
        if stab:val*=A(x).sqrt()
        for y in a[i+1:]:
            val*=(x-y)*(1+x+y)
    assert val>0
    return val

@lru_cache(None)
def mesh(r,d):
    assert r>=3
    cells=[R.legendre_p_root(r,k,weight=True) for k in range(r)]
    return [(z,b*((1-z*z)**d/beta(2*d,0).sqrt() if d else (pi*z/2).cos())) for z,b in cells]

def transcost(x,m,c,w,r,d,scale):
    assert w>1
    if d:
        norm=1+4*d/(3*R(4*d-1).sqrt()*beta(2*d,0)*w**2)
    else:
        norm=1+R("1.21")/(pi*w*(4*w*w-1))
    val=[zero]*5
    for z,cs in mesh(r,d):
        y=w*z
        B=m*A(x+(y+1)/(3*m))
        assert B>0
        term=cs*(c*y/2-y*y/(4*B)*(1-1/(8*B))).exp()
        for k in range(5):
            val[k]+=term*z**k
    # Bernstein ellipse of parameter 2, using |z| <= 5/4.
    rad=R(5)/4
    y=w*rad
    lo=x+(1-y)/(3*m)
    assert lo>0
    b=m*A(lo)
    amp=(1+rad*rad)**d/beta(2*d,0).sqrt() if d else (pi*rad/2).exp()
    amp*=(abs(c)*y/2+y*y/(4*b)*(1+1/(8*b))).exp()
    rem=(16*rad**4*amp/2**(2*r)).upper()
    return (w*norm).log(),Poly([(v+BOX*rem)*(scale*w)**k/facts[k] for k,v in enumerate(val)])

def dimension(a,b,u,m,L,w,B,r,shape,last,tilt,ramp):
    logpref=(pref(a)/pref(b,True)).log()
    error=sum(1/(12*(m*x-rad-1)) for x,rad in zip(a[:-1] if last else a,B))
    error+=sum(1/(12*(m*x-1))+1/(8*m*A(x-1/m)) for x in b)
    for i,x in enumerate(b):
        # Taylor upper bounds on negative stabilizer log prefactors.
        error+=1/(2*(m*(1+2*x)-2)**2)
        error+=(1/(m*x-1)**2+1/(m*(1+x)-1)**2)/16
        for y in b[i+1:]:
            error+=(1/(m*(x-y)-2)**2+1/(m*(1+x+y)-2)**2)/4
    grad=[2/(1+2*x)+sum(1/(x-y)+1/(1+x+y) for j,y in enumerate(a) if j!=i)
          for i,x in enumerate(a)]
    assert grad[0]>0
    rem=L*T0*grad[0]/(m*u[0])
    S=4/u[0]/ramp.norm.sqrt()
    rem+=(1+ramp.fourier*u[0]**2/12).log()
    rem+=(u[0]*S*S).log()
    B1=m*A(a[0]+(B[0]+1)/(3*m))
    assert B1>1
    alpha=((1-1/(8*B1))/(4*B1)).sqrt()/u[0]
    mg=Poly([(L*T0*alpha)**k/facts[k] for k in range(5)])
    mg=(mg*Poly([ramp.gamma(k,alpha,facts[k]) for k in range(5)])).truncate(5)
    for i,x in enumerate(a[1:],1):
        c=(grad[i]-grad[0]*u[i]/u[0])/m-tilt[i]
        scale=-alpha*u[i]
        if last and i==len(a)-1:
            val,co=last.cost(m,c,scale)
        else:
            val,co=transcost(x,m,c,w[i],r,shape[i],scale)
        mg=(mg*co).truncate(5)
        rem+=val
    total=mg[0]-2*mg[2]+12*mg[4]
    rem+=2*total.upper().min(mg[0].upper()).log()
    return logpref+error+rem-(2*pi*m).log()/2

def score(start,end,rows,widths,L0="8.264",r=48,verbose=False,shape=None,discrete=None,tilts=None,wall=False):
    assert type(start)==type(end)==int and 10000<=start<=end
    a,b,u,F,Z,U=data([R(str(x)) for x in rows])
    assert 0<Z<1 and all(f>0 for f in F)
    p=len(a)
    shape=[0]+(shape if shape is not None else [0]*(p-1))
    assert len(shape)==p and all(type(d)==int and d>=0 for d in shape)
    k=2*p+1
    n=R(start).union(R(end))
    m=n-k
    assert len(b)==len(widths)==p-1 and m>4 and k>=3
    last=None
    leading=U+(Z/2).log()/2+goal
    if discrete:
        j=p-1
        x=a[j]
        last=Last(x*(R(start+end)/2-k),discrete)
        t=last.x/m
        a,b,u,F,Z,U=data([R(str(x)) for x in rows[:-1]]+[t])
        assert all(t>0 for t in F) and 0<Z<1
        g=HALF/t+HALF/(1+t)-2/(1+2*t)
        g+=sum(1/(t-y)+1/(1+t+y) for y in b)
        g-=sum(1/(t-y)+1/(1+t+y) for y in a[:-1])
        d=g*F[-1]-sum((1/(t-y)+1/(1+t+y))*f for y,f in zip(a[:-1],F))
        leading+=(t-x)*(u[-1]-d/Z)
    tilt=[zero]+[R(str(y))/(x*m).sqrt() for x,y in zip(a[1:],tilts or [0]*(p-1))]
    assert len(tilt)==p
    u=[x+y for x,y in zip(u,tilt)]
    assert all(x>0 for x in u)
    L0=R(str(L0))
    L=L0*m.root(3)
    w=[None]+[R(str(y))*(m*x).sqrt() for x,y in zip(a[1:],widths)]
    if last:w[-1]=last.w
    B=[((1-T0)*L+sum(j*l for j,l in zip(u[1:],w[1:])))/u[0]]+w[1:]
    X=[x+((rad+1)*BOX-(p-i-HALF))/m for i,(x,rad) in enumerate(zip(a,B))]
    Y=[x+(BOX-(p-j-1))/m for j,x in enumerate(b)]
    if last:X[-1]=(1+BOX)*last.J/(2*m)
    assert X[0]+(p-1)/m<1 and (last or X[-1]>0),(X[-1],float(B[-1]))
    assert all(X[i]>y>X[i+1] for i,y in enumerate(Y))
    ramp=Ramp(P,L,I0,T0,K0,K2,u,wall)
    angular_rem=angular(a,b,u,F,Z,m,L,w,shape,last,ramp,verbose)
    D=dimension(a,b,u,m,L,w,B,r,shape,last,tilt,ramp)
    airy=L0*T0+(1+k/m)**(R(2)/3)*K0*sum(f*y*y for f,y in zip(F,u))/(2*L0**2*Z)
    rest=1+((n+2)/R("3.76")).log()-k*U+D+(1+k/m)*angular_rem
    result=airy+n.root(3)**2*leading+rest/n.root(3)
    if verbose:
        print("D",D,"angular_rem",angular_rem,"rest",rest,"gap",n*leading,"airy",airy)
    return result
