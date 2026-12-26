"""A compact, continuous boundary perturbation of the longitudinal Airy profile."""
from flint import arb as R

zero=R(0)
box=R(0,1)
knots=[R(x)/10 for x in [0,5,14,20,28,40,60,100,160,240,320]]
values=[R(x)/100 for x in [0,6,-41,-37,-54,-60,-63,-57,-42,-22,0]]
slopes=[(y-x)/(b-a) for a,b,x,y in zip(knots,knots[1:],values,values[1:])]+[zero]
ramps=[(y,c-b) for y,b,c in zip(knots[1:],slopes,slopes[1:])]
G=knots[-1]
assert all(abs(v)<=1 and v>=-y/2 for y,v in zip(knots,values))

def expmom(k):
    t=zero
    for y,a in ramps:
        e=(-y/2).exp()
        I=[2*(1-e)]
        for j in range(1,k+2):
            I.append(2*j*I[-1]-2*y**j*e)
        t+=a*(y*I[k]-I[k+1])
    return t

def mixed(h):
    total=first=zero
    for x,a in ramps:
        for y,b in ramps:
            z=y-h
            if z<=0:continue
            d=x.min(z).max(zero)
            u=(x-d)*(z-d)
            v=x+z-2*d
            total+=a*b*(u*d+v*d*d/2+d**3/3)
            first+=a*b*(u*d**2/2+v*d**3/6+d**4/12)
    return total,first

def powers(h,n):
    # Integral of r(t) (t+h)_+^k, k>=1.
    if h>=0:
        return [sum(a*((y+h)**(k+2)-h**(k+2)-(k+2)*y*h**(k+1)) for y,a in ramps)
                /((k+1)*(k+2)) for k in range(n)]
    assert h<0
    return [sum(a*(y+h).max(zero)**(k+2) for y,a in ramps)
            /((k+1)*(k+2)) for k in range(n)]

class Ramp:
    def __init__(self,P,L,I0,T0,K0,K2,u,active):
        self.live=active
        self.T=T0
        self.L=L
        self.old=I0*L**3
        self.norm=self.old
        self.fourier=2*(K0+K2.sqrt())/L**2
        if not active:return
        assert L>300 and all(T0*L>G+x for x in u)
        assert G*(1-G/L)**12>1 and (1-2/L)**12>R(1)/2
        self.co=[R(P[k])*L**(1-k) for k in range(len(P))]
        self.h=u
        self.delta=2*self.cross(zero)[0]+mixed(zero)[0]
        self.norm+=self.delta
        assert self.norm>0
        energy=sum((b-a)*t*t for a,b,t in zip(knots,knots[1:],slopes))
        jumps=sum(abs(a)*(y+1) for y,a in ramps)
        self.fourier=(4*(I0*L*K0+energy)+2*(self.norm*K2*I0/L).sqrt()+2*jumps)/self.norm

    def cross(self,h):
        p=powers(h,len(self.co)+1)
        return sum(x*y for x,y in zip(self.co,p)),sum(x*y for x,y in zip(self.co,p[1:]))

    def moments(self,i,base):
        if not self.live:return base,zero
        h=self.h[i]
        p,q=self.cross(h)
        r,s=self.cross(-h)
        t,u=mixed(h)
        m0=p+r+t
        m1=self.T*m0-(q+s+u+h/2*(r+t-p))/self.L
        delta=[m0,m1]+[box*(G*(G+h+1)*self.T**k).upper() for k in range(2,len(base))]
        return ([(self.old*c+d)/self.norm for c,d in zip(base,delta)],
                (m0-self.delta*base[0])/self.norm)

    def gamma(self,k,alpha,factorial):
        val=(k+1)*2**k
        if self.live:val+=expmom(k)/(4*factorial)
        return val*(-alpha)**k
