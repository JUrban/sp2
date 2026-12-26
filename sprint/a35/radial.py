"""Directed verification of radial transfer using Casimir moments. See radial.md."""
from check import A,ctx,edge,dimensions
from math import comb, factorial
from pathlib import Path
import json
import sys
if not __debug__:
    raise RuntimeError("Enable assertions")
scale=1<<72

def action(n,k,m,v,need_J=True,need_D=True):
    """Integer arrays for 2^72 Jbar v and 2^73 Dbar v on the full graph."""
    J,D={},{}
    for t,b in v.items():
        i,j,h=t
        assert all(type(u) is int for u in (i,j,h,b))
        assert i>=k>=j>=m>=h>=0
        x,y,z=2*i+n-2,2*j+n-4,2*h+n-6
        for other,p,q,r,valid in [((i+1,j,h),x,y,z,True),
                                   ((i,j+1,h),y,x,z,j<k),
                                   ((i,j,h+1),z,x,y,h<m)]:
            if valid:
                c=edge(n,p,q,r,k,m)
                a=v.get(other)
                if need_J:
                    J[other]=J.get(other,0)+b*c
                    if a is not None:J[t]=J.get(t,0)+a*c
                if need_D:
                    d=(p+1)*c
                    D[other]=D.get(other,0)-b*d
                    if a is not None:D[t]=D.get(t,0)+a*d
        for other,p,q,r,valid in [((i-1,j,h),x,y,z,i>k),
                                   ((i,j-1,h),y,x,z,j>m),
                                   ((i,j,h-1),z,x,y,h>0)]:
            if valid and other not in v:
                c=edge(n,p-2,q,r,k,m)
                if need_J:J[other]=J.get(other,0)+b*c
                if need_D:D[other]=D.get(other,0)+b*c*(p-1)
    return J,D

def norm(v):
    return A(sum(t*t for t in v.values())).sqrt()
def dot(v,w):
    return sum(t*w.get(i,0) for i,t in v.items())

def angular(n,k,m,p,v,w,b,a):
    """Return the unweighted base bound, s and the derivative ratio L."""
    ctx.prec=160
    assert all(type(t) is int for t in (n,k,m,p,a))
    assert n>=8 and k>=m>=0 and a>0
    assert type(v) is dict and v and type(w) is dict and w
    q=10**13
    assert 0<p<q
    s=A(p)/q
    c=(1-s)/(n-1)
    tmax=s+4*c
    assert tmax<1
    root,rank=dimensions(n,k,m,v)
    assert root>0 and rank>0
    Jv,Dv=action(n,k,m,v)
    for i,x in v.items():
        assert q*Jv.get(i,0)>=(p*x)*scale
    den=q*dot(v,Jv)-p*scale*dot(v,v)
    assert den>0
    base=(q-p)*scale*root**2*((1-s)/2)**(A(n)/2)/(den*rank)

    # Control a_v = (D-J)v and two derivative tests.
    eps=A(6)/scale
    B=n+2*max(i for i,_,_ in v)+8
    for i,t in Jv.items():Dv[i]-=2*t
    N=norm(v)
    e=(B+1)*eps*N
    Abar=norm(Dv)/(2*scale)
    energy=c*c*(Abar+e)**2
    assert type(b) is dict and b.keys()==v.keys()
    Jb,Db=action(n,k,m,b)
    M=norm(b)
    G_b=norm(Db)/(2*scale)+B*eps*M
    for i,t in Dv.items():Dv[i]=q*(t-2*Jb.get(i,0))
    for i,x in b.items():Dv[i]=Dv.get(i,0)+p*(2*scale)*x
    del Db,Jb
    _,u=action(n,k,m,Dv,False,True)
    Hbar=norm(Dv)/(q*2*scale)
    err=e+eps*M
    G=norm(u)/(q*4*scale**2)+eps*B*Hbar+B*err
    del Dv,u
    derivative=c**3*(Hbar+err)*G/(1-tmax*tmax)
    slope=c**5*M*G_b/(1-tmax*tmax)

    # Positive overlap with w and the Hardy inequality at s.
    Jw,_=action(n,k,m,w,True,False)
    W=norm(w)
    overlap=dot(v,w)-A(dot(Jv,Jw))/(scale**2)-(2+eps)*eps*N*W
    assert overlap>0
    for i,x in w.items():Jw[i]=q*Jw.get(i,0)-p*scale*x
    # Terms outside support(w) were not multiplied by q.
    rsq=sum(t*t if i in w else (q*t)**2 for i,t in Jw.items())
    R=(A(rsq).sqrt()/(q*scale)+eps*W)/c
    test=overlap**2/(R*R+a*a*W*W)
    lower=(test-4*energy)*a/10
    assert lower>0
    return base,s,((derivative/lower).sqrt(),(slope/lower).sqrt())

def moments(t):
    # int_0^t x^j x^3 exp(-x)/6 dx for 0<=j<=5
    t=A(t)
    out=[]
    for j in range(6):
        tail=(-t).exp()*sum(t**k/factorial(k) for k in range(j+4))
        out.append((factorial(j+3)//6)*(1-tail))
    return out

def pair(n,s,L,D,T=11):
    """Return the upper sign test value and the radial multiplier."""
    assert type(T) is int
    N=n-1
    h=A(T)/N
    c=(1-s)/N
    assert 0<D<4 and T>4 and h.cosh()-1<(1-s)*(((A(T)-D)/N).exp()-1)
    # Ignore all pairs with x>=T and v<=D. For the retained triangle
    # v>=-1 suffices. If v<=-1, all pairs have t<=s.
    assert h.cosh()-1<(1-s)*((A(1)/N).exp()-1)
    assert s+4*c<1 and h.cosh()-(1-s)*((A(T)+1)/N).exp()>0
    eta=A(T*T)*h.cosh()/(2*(1-s)*N)
    delta=A((T+1)**2)*((A(T)+1)/N).exp()/(2*N)
    assert s-c*(T+1+delta)>0
    assert eta<T
    # H(g) is an upper envelope at the true scaled cosine deviation.
    l=L[0]+c*(2*s+4*c)/(1-(s+4*c)**2)*(1+4*L[0]+8*L[1])
    b=L[1]/2
    assert l>0 and b>=0
    K=(1+4*l+16*b)*(1+12*l+80*b)
    Q=eta/(T*T)
    correction=K*Q/5
    R=A(2)*((A(T)+1)/N).exp()/(5*N)
    m=moments(T)
    def test(v):
        # Integrate a convex majorant of H(v-x), plus the correction.
        cut=moments(v) if v>0 else [0]*6
        def integral(j,absolute=False):
            def poly(row):
                return sum(comb(j,k)*v**(j-k)*(-1)**k*row[k] for k in range(j+1))
            if absolute and j%2:return 2*poly(cut)-poly(m)
            return poly(m)
        return (integral(1)+(2*l+R)*integral(2)+(l*l+2*b)*integral(3,True)
                +2*l*b*integral(4)+b*b*integral(5,True)+correction*m[2])
    sign=test(A(-1)).max(test(D))
    t=h*n
    multiplier=2*(-D*n/(2*N)).exp()/(1-(1+t)*(-t).exp())**2
    return sign,multiplier

def bound(n,k,m,p,v,w,b,a,D,T=11):
    base,s,L=angular(n,k,m,p,v,w,b,a)
    sign,ratio=pair(n,s,L,A(D),T)
    assert sign<0
    return base*ratio

def replay(records,*,load=None):
    for rec in records:
        args=rec['args']
        n,k,m=args[:3]
        a=rec['a']
        if load is None:
            from propose_radial import propose
            p,v,w,b=propose(args,a,rec['batch'],rec['degree'])
        else:
            p,v,w,b=load(rec)
        bd=bound(n,k,m,p,v,w,b,a,rec['D'],rec['T'])
        print(n,k,m,len(v),len(w),bd.str(12),flush=True)
        assert bd<A(rec['upper'])
    print("verified",len(records))

if __name__=="__main__":
    data=json.loads(Path(__file__).with_name('radial.json').read_text())
    replay([rec for rec in data if not sys.argv[1:] or str(rec['args'][0]) in sys.argv[1:]])
