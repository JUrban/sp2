"""Independent formula spot checks, supplemental to replay.py."""
from fractions import Fraction
from math import comb,factorial
from ranges import cases
from enclose import R,data,P,I0,K0,K2,T0,longitudinal,Ramp,beta,poly_trans
from ramp import knots,values


def harmonic(n,j):
    return comb(n+j-1,j)-(comb(n+j-3,j-2) if j>=2 else 0)

def original(n,u):
    val=Fraction(1)
    for i,x in enumerate(u,1):
        val*=harmonic(n-2*i+2,x)
        for j,y in enumerate(u[i:],i+1):
            val*=Fraction((x-y+j-i)*(x+y+n-i-j),(x+j-i)*(x+n-i-j))
    assert val.denominator==1
    return val

def centered(n,u,stab):
    p=len(u)+stab
    m=n-2*p-1
    x=[2*v+2*(p-i)+1-stab for i,v in enumerate(u,1)]
    val=Fraction(1)
    for i,t in enumerate(x,1):
        q=(t-1+stab)//2
        val*=Fraction((m+t)*factorial(m+q),
                      factorial(q-stab)*factorial(m+2*(p-i)+1-stab))
        for s in x[i:]:
            val*=Fraction((t-s)*(2*m+t+s),4)
    return val

def weyl():
    count=0
    for p in range(2,7):
        for n in range(35,47):
            for j in [0,1,7]:
                for stab in [0,1]:
                    u=[(p-i-stab)**2+j for i in range(1,p-stab+1)]
                    assert centered(n,u,stab)==original(n-stab,u)
                    count+=1
    print(count,"exact dimension checks")

def nodes(q,a,b):
    for i in range(q):
        y,w=R.legendre_p_root(q,i,weight=True)
        yield ((b+a)+(b-a)*y)/2,(b-a)*w/2

def base(t):
    c=[100000,99697,71995,23801,4608,5502,0,686,179,36,35,11,0]
    return t*sum(y*comb(12,j)*t**j*(1-t)**(12-j) for j,y in enumerate(c))/100000

def profile(t,L):
    v=L*base(t/L)
    for j,(x,y) in enumerate(zip(knots,knots[1:])):
        if x<t<y:return v+((y-t)*values[j]+(t-x)*values[j+1])/(y-x)
    assert t>knots[-1]
    return v

def direct(h,L):
    mesh=sorted([*knots,*[t-h for t in knots if t>h and h>0],L-h])
    mass=first=R(0)
    for x,y in zip(mesh,mesh[1:]):
        assert y>x
        for t,w in nodes(16,x,y):
            val=profile(t,L)*profile(t+h,L)*w
            mass+=val
            first+=val*(T0-(t+h/2)/L)
    return mass,first

def longitudinal_check():
    count=0
    for j in (1,3,7):
        u=data([R(str(x)) for x in cases[j][0]])[2]
        L=R(600)
        rr=Ramp(P,L,I0,T0,K0,K2,u,True)
        D=direct(R(0),L)[0]
        assert D.overlaps(rr.norm)
        for i,h in enumerate(u):
            pair=direct(h,L)
            raw=[longitudinal(k)(h/(2*L)) for k in range(2)]
            values,delta=rr.moments(i,raw)
            assert all((v/D).overlaps(w) for v,w in zip(pair,values))
            assert (pair[0]/D).overlaps(raw[0]+delta)
            count+=1
    print(count,"independent longitudinal overlap checks")

def transverse_check():
    count=0
    for h in [R(0),R(1)/20,R(1)/3]:
        b=1-h
        vals=poly_trans(7,b,12)
        for k,x in enumerate(vals):
            result=sum(w*t**k*((1-(t+h)**2)*(1-(t-h)**2))**7
                       for t,w in nodes(24,R(0),b))*2/beta(14,0)
            assert x.overlaps(result)
            count+=1
    print(count,"independent transverse overlap checks")

if __name__=="__main__":
    weyl()
    longitudinal_check()
    transverse_check()
