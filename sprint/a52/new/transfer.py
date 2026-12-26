"""Directed residual exponents. The discrete search produces only trial h values."""
from spec import I,S,g,D,log,log2,sq,pi,table,lines,upper
import numpy as np


def as_float(v):
    return v.lo/S

def search_grid():
    # The check below uses j/10000 in all accepted tests.
    H=np.arange(3100,14801)/10000.
    K=H+as_float(g)
    E=np.full_like(H,as_float(table[-1][1]))
    for (_,err),(next_x,_) in zip(table,table[1:]):
        z=np.minimum(1.,K*as_float(next_x))
        E=np.maximum(E,as_float(err)+np.log(z)+1-z)
    return H,K,E

H,K,E=search_grid()
def candidate(l,r,beta):
    a,b=as_float(l),as_float(r)
    cap=np.maximum(E,np.log(K)+1e-5-a*H*H/K)
    slope=H+as_float(beta-g)
    worst=cap+np.maximum(a*slope-np.log(a*H),b*slope-np.log(b*H))
    return I(int(np.argmin(worst))+3100)/10000

score=[]
def check(l,W,h,goal=I('-1e-6')):
    k=h+g
    C=h-g
    assert (C.lo>=0 or h is g) and C<I('1.2') and k<2
    exps=[W+log(k/h)+I('1e-5')-l*sq(h)/k,W-log(h)+table[-1][1]]
    for (_,err),(Y,_) in zip(table,table[1:]):
        x=k*Y
        cost=x-1-log(x) if x<1 else I(0)
        exps.append(W-log(h)+err-cost)
    if all(t<goal for t in exps):
        score.append(max(exps,key=lambda x:x.hi))
        return True
    return False

def verify(l,r,beta,B,depth=0):
    h=candidate(l,r,beta)
    bound=lambda x: B+(beta+h-g)*x-1-log(x)
    W=max((upper(bound(t)) for t in (l,r)),key=lambda t:t.hi)
    if check(l,W,h):
        return 1
    assert depth<22
    t=(l+r)/2
    return verify(l,t,beta,B,depth+1)+verify(t,r,beta,B,depth+1)

def short():
    a,b,l,r=lines[0]
    assert l.lo==I('.15').hi and r.hi==table[0][0].lo
    assert 4*l<I('.6366')
    for t in [l,r]:
        assert b+a*t-1-log(t)+I('1e-5')<I('-.001')
    a,b,_,_=lines[1]
    assert a>0 and a*I('.45')<1 and 1/r<4
    for (_,e),(y,_) in zip(table,table[1:]):
        x=min(y,I('.45'),key=lambda t:t.hi)
        assert b+a*x+e<I('-.001')
        if x.lo==I('.45').hi:return
    raise AssertionError()

def costs(n):
    m=I(5*10**10)
    assert (2*pi).sqrt()*(1/(12*m)).exp()<3
    assert 3*6*12*(1+1/(m-1))/(2*pi)<40
    assert 3*(8+8/(m-1))/(2*pi)<40
    assert I('.25')<I('.28')
    assert 1+43*4*m*(1+2*m)+4*m*(2*m+2)<600*m*m
    assert (n+1)*40*m.sqrt()*8*600*m*m < 10**12*m**5
    assert 40*m.sqrt()*(1+44*4*m*(1+4*m)) < 10**12*m**5
    assert log(10**12*m**5)<I('1e-7')*m
    R=(1+sq(D)).sqrt()
    assert R<I('2.266') and D/R>I('.897')
    assert I('1.23')*I('.99')>D-1+I('.01')
    assert I('.99')*I('1.897')*I('1.23')>I('2.309')
    assert R-D<I('.233') and I('1.01')*I('.233')<I('.236')
    assert D>I('2.02') and I('1.48')*I('.99')+1-D-I('.005')>0
    assert 2*I('.99')*I('.897')*I('1.48')>2*I('1.267')+I('.01')
    assert I('1.2')*I('.233')<(D-1-I('.005'))/2
    assert I('.0001')*m>log(10) and 2*I('1.1')*(1+I('.236'))<3
    assert 8*10**6<60**4

if __name__=='__main__':
    short()
    start=I('.45')
    n=0
    for beta,B,l,r in lines[1:]:
        assert start.hi==l.lo and l<r
        n+=verify(l,r,beta,B)
        start=r
    assert start.lo==I(6).hi
    assert check(start,log(I('.28')),g,I('-.001'))
    costs(n)
    print("Subintervals",n,"worst",max(score,key=lambda t:t.hi).display())
    print("Tail residual",score[-1].display())
