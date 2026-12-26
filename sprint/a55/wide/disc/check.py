"""Directed Fourier integral using a polynomial in the disk coordinate."""
from flint import arb as Q,acb as C,acb_mat as Mat,ctx
from math import factorial
ctx.prec=128
if not __debug__: raise RuntimeError("Enable assertions")
pi=Q.pi()
T,p=pi/2,2/pi
chi=T*T/3
Y0=Q("2.13855")
c=Q(".3124486")
H=(pi*Y0).cosh()
b=Q("1.072076")*pi*c/(2*H*H)
rho=b.sqrt()
m0,m1=2*10**9,225*10**7
M0,M1=m0*rho**3,m1*rho**3
L=Q("1.625")
eps=Q(".002")
lam=Q(".0175")
gam=Q(".00231")
r=Q(".5")
k=chi*L**2/2
D=k*L/3
f0=k*eps/2+rho/(4*Q(".49"))
params=list(map(Q,("1","1.849","-3.378","4.062","-4.637","1.604")))
poles=[tuple(map(Q,row)) for row in [
    (".042",".000111"),(".0985",".000961"),(".2481",".01618"),(".4699",".000767")]]
Y=Q("4.5")
scale=Q("2.58")
norm=scale*(m1*b).sqrt()/pi
Xmax=Q(36)
deg=48
rad=Q(".03")
def poly(x):
    y=params[-1]
    for v in params[-2::-1]:
        y=y*x+v
    return y
def U(w):
    v=(pi*w).sin()/H
    R=(1-v*v).sqrt()
    return c/H*(v/(1+R)+sum(2*d*v*R/(1-(1-B*B)*v*v) for B,d in poles))
div=[Q(1)]
for j in range(1,9):
    div.append(-sum(div[-i]*(-pi*pi)**i/factorial(2*i+1) for i in range(1,j+1)))
# D(1+v) - log T, through degree 17.
tail=Q(11)*Q(".008")**18/(18*Q(".8")**17*(1-Q(".008")/Q(".8")))
assert Y*rho<Q(".008")
def DD(v):
    u=v
    ans=v
    for j in range(1,9):
        u=u*v
        ans+=div[j]*u/(2*j)
        u=u*v
        ans+=div[j]*u/(2*j+1)
    z=Q(0,tail)
    return ans+C(z,z)

def sample(y):
    z=C(0,y)
    s=z+eps
    S=(L**2+s**2).sqrt()
    h=L/(S+s)
    v=s/(L+S)
    V=D*((h**3+3*h)/4-1)
    w=rho*z
    Z=(1-w)*(T*w).tan()/(T*w)  # p Z(1-w)
    W=(w*w).exp()*poly(v)*((1+r)/(r+S/L))**2
    A=(DD(-w)-Z+1+U(w))/rho**3-lam*z+V+f0
    return W,A,(1-Z)/rho

def mesh():
    cells=[]
    def add(a,b,n):
        for i in range(n):
            x=a+(b-a)*i/n
            y=a+(b-a)*(i+1)/n
            h=(y-x)/2
            assert h<Q(".030001")
            assert (h<Q(".001001") or L-y>2*h-Q("1e-20") or x-L>2*h-Q("1e-20"))
            cells.append(((x+y)/2,h))
    add(Q(0),L-32*eps,27)
    for i in (16,8,4,2,1):add(L-2*i*eps,L-i*eps,1)
    add(L-eps,L+eps,2)
    for i in (1,2,4,8,16):add(L+i*eps,L+2*i*eps,1)
    add(L+32*eps,Y,47)
    return cells

def nodes():
    roots=[Q.legendre_p_root(deg,i,weight=True) for i in range(deg)]
    vals=[]
    for y,h in mesh():
        for x,w in roots:
            a,d,f=sample(y+h*x)
            vals.append((norm*w*h*a,d,f))
    print("Quadrature nodes",len(vals),flush=True)
    return vals

def bounds(vals,l,h,t):
    # Reweight by R(T(1-b*t)).
    q=t*rho
    d=((1-t*b).log()+t*b)/rho**3
    vals=[(W,A-d,B-q) for W,A,B in vals]
    m=Q((M0+M1)/2,(M1-M0)/2)
    z=Q((l+h)/2,(h-l)/2)
    weights=[abs(W)*(m*A.real+z*B.real).exp().upper() for W,A,B in vals]
    da=sum(abs(A)**2*w for w,(_,A,_) in zip(weights,vals))
    db=sum(abs(B)**2*w for w,(_,_,B) in zip(weights,vals))
    return vals,da,db

def table(vals,l,h,nm,nz):
    left=Mat(nm+1,len(vals),[W*((M0+(M1-M0)*i/nm)*A).exp() for i in range(nm+1) for W,A,B in vals])
    cap=Q(-1)
    for j in range(0,nz+1,64):
        z=[l+(h-l)*i/nz for i in range(j,min(j+64,nz+1))]
        right=Mat(len(vals),len(z),[(x*B).exp() for _,_,B in vals for x in z])
        J=left*right
        for i in range(nm+1):
            for ix in range(len(z)):
                cap=cap.max(J[i,ix].real.upper())
    return cap


bands=[
 ("-.0281","-.013","0",50,2),
 ("-.013","64","0",17,620),
 ("64","115","0",10,220),
 ("115","175","0",18,285),
 ("175","235","0",34,450),
 ("235","265","22",16,136),
 ("265","330","22",13,225),
 ("330","437","22",9,215)]
def prove():
    vals=nodes()
    assert -M1*gam>Q("-.0281") and M1*Xmax<437
    for l,h,t,nm,nz in bands:
        l,h,t=map(Q,(l,h,t))
        v,da,db=bounds(vals,l,h,t)
        peak=table(v,l,h,nm,nz)
        E=da*((M1-M0)/nm)**2/8+db*((h-l)/nz)**2/8
        assert peak+E<Q(".755" if t<1 else ".02")
        print("Range",l.str(6),h.str(6),t.str(5),"D_A",da.str(7),"D_B",db.str(7),"grid",peak.str(10),"loss",E.str(8),"total",(peak+E).str(10),flush=True)
if __name__=="__main__":prove()
