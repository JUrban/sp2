"""Directed checks on a product correction for the Laguerre packet."""
from flint import arb as A,ctx
from model import model
ctx.prec=128
if not __debug__:
    raise RuntimeError("Enable assertions")
model0=model(A)
P=[(x,y,x*x+y*y,c,c+A('5e-15','5e-15')) for x,y,c in model0]
H=A('.5')

def real(r):
    y=A(0); nd=A(0); d=A(0); e=A(0)
    for a,b,w,c,nu in P:
        q=(r-a)*(r-a)+b*b
        if not q>0: return None
        y+=c*(q/((H-a)**2+b*b)).log()
        nd+=2*c*(r-a)/q
        d+=2*c*(b*b-(r-a)*(r-a))/(q*q)
        e+=2*nu*r*(r-a)/q
    return y,nd,d,e

def verify_real(l=A(0),h=A(3),n=0):
    r=(l+h)/2
    z=real(A(r,(h-l)/2))
    if z is not None:
        y,d,dd,der=z
        if der<A('.90') and der>-1:
            if l>=A('.499') and h<=A('.501') and dd>0:
                return 1
            if y>0 or real(r)[0]>abs(d)*(h-l)/2: return 1
    assert n<30,(l,h,z)
    return verify_real(l,r,n+1)+verify_real(r,h,n+1)

def check(t,u,l):
    h=1-t; x=t*t; b=A(0); slope=A(0)
    for a,_,w,_,c in P:
        g=t-a*h
        q=g*g+(w-a*a)*h*h
        if not q>0: return False
        b+=2*t*g*c/q
        K=4*t*h*(a*(x+w*h*h)+(u-2)*w*t*h)/(q*q)
        if l==0:
            z=K
        else:
            d=1+l*K
            if d<0: return False
            if not d>0: d=A(d.upper())
            if not d>0: return False
            z=d.log()/l
        slope+=c*z/2
    return b<A('.95') and b>-1 and b+slope<A('.99')
def verify(l=A(0),h=A(1),y=A(0),z=A(2),n=0):
    t=(l+h)/2; u=(y+z)/2
    if check(A(t,(h-l)/2),A(u,(z-y)/2),y):return 1
    assert n<52,(l,h,y,z)
    if n%3==2:return verify(l,h,y,u,n+1)+verify(l,h,u,z,n+1)
    return verify(l,t,y,z,n+1)+verify(t,h,y,z,n+1)
if __name__=='__main__':
    assert real(A('.5','.001'))[2]>0
    assert sum(c for a,b,w,v,c in P)<A('.25')
    assert all(0<a<A('1.6') and 0<b<1 and a<A("15.5")*b and c>0 for a,b,w,v,c in P)
    assert sum((b*b/((H-a)**2+b*b)).log() for a,b,w,v,c in P)>-14
    print('Real intervals',verify_real(),flush=True)
    print('Angular boxes',verify(),flush=True)
    ds=[(A('1.001')*(1+(a/b)**2).sqrt(),c) for a,b,w,v,c in P]
    assert 2+sum(2*c*d*(1+d)*(1+2*d) for d,c in ds)<77
    assert 2+sum(2*c*d*(1+d) for d,c in ds)<10
    print("Saddle derivative bounds pass from m=1e14")
