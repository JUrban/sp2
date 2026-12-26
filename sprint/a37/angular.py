"""Directed Fourier coefficient bounds using the cap estimates of Astra 42."""
from positive import *
alpha=A('.9999985','5e-7')
p0=alpha/(1+alpha)
def h(x):return (1+x)*(1+x).log()-x*x.log()

def log_product(X,Y):
    V=0
    for a,b,w,c,nu in P:
        x=X-a
        q2=(x*x-Y+b*b)**2+4*x*x*Y
        if not q2>0:
            q2=q2.upper()
            if not q2>0: return None
        V+=nu/2*(q2/((H-a)**2+b*b)**2).log()
    return V

def small(u,l,c):
    J=2*alpha*(1+alpha)
    slope=A(0)
    for a,b,w,v,nu in P:
        q=(H-a)**2+b*b
        K=4*H*(a*(H*H+w)+(u-2)*w*H)/(q*q)
        if l==0:
            z=K
        else:
            d=1+l*K
            if not d>0:d=d.upper()
            if not d>0:return False
            z=d.log()/l
        slope+=nu*z/2
    d=(1+J*u.upper()).log()/u.upper()
    return slope-d/2 + A('.45')*c*alpha*(1+2*alpha)/(1+J*u)<A('-.1')

def big(u,c,D,caps):
    r=A('.95')
    v=A('.74')-r*u
    y=r*r*u*(2-u)
    d=A('.26')**2+2*r*A('1.21')*u
    L=log_product(v/(2*p0),y/(2*p0)**2)
    if L is None:return False
    zz=A('.74')**2+2*r*A('.21')*u
    W=-h(alpha)-alpha*zz.log()/2-d.log()/2+L
    C=c/(1+alpha)*(1-v)/d
    g=(1+(1+D*D).sqrt()-D)/4
    j=C+g; k=j+g
    if not C>0 or not k<2:return False
    margin=A('-.0002')
    if not W+(k/j).log()+A('.013')-A('.45')*j*j/k<margin:return False
    for (_,epsilon),(end,_) in zip(caps,caps[1:]):
        z=k*end
        cost=z-1-z.log() if z<1 else A(0)
        if not W-j.log()+epsilon-cost<margin:return False
    return W-j.log()+caps[-1][1]<margin

def verify(fn,l=A(0),r=A(2),n=0):
    t=(l+r)/2
    if fn(A(t,(r-l)/2),l): return 1
    assert n<40,(l,r)
    return verify(fn,l,t,n+1)+verify(fn,t,r,n+1)

def verify_packet(d,use_caps=True):
    D=A(d)
    c=(D-1)/2
    caps=[(A('.337'),A('.1003')),(A('.40'),A('.03553')),(A('.52'),A('.00898'))]
    if use_caps:
        caps.extend([(A('.65'),A('.00241')),(A('.75'),A('.00036'))])
    else:
        caps.append((A('.583'),A('.00745')))
    assert A('.15')*c>A('.013')+A('.003')
    for (_,delta),Y in zip(caps,(A('.40'),A('.45'))):
        assert c*Y<1 and 1+Y.log()+delta-c*Y<A('-.003')
    print('D',d, 'short',verify(lambda u,l:small(u,l,c)),'long',verify(lambda u,l:big(u,c,D,caps)),flush=True)

if __name__=='__main__':
    verify_packet('2.07')
    verify_packet('2.084',False)
    for D,Y in ((A('2.07'),A('2.17363')),(A('2.084'),A('2.18727'))):
        pi=A.pi()
        t=(-pi*Y).exp()
        x=(Y+t/2)/(1-2*Y*t)
        assert x-1/(4*x)>D
        assert (pi/2+2*pi*Y*Y)*t<1
        assert 2/pi*(1-2*t*t)>A('.6366')
        print('Height',Y.str(7),'ratio',(x-1/(4*x)).str(12))
