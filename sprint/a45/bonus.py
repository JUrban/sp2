
"""The regular triple moment computation and the derivative of Li's polynomial."""
from angular import *
from math import factorial
from itertools import product

def regular():
    d=arb(17)/100
    c=10**6*4*arb.pi()/945*d**4*d.sqrt()*8*arb(2).sqrt()
    def F(t):
        z=2/(1+(1+t).sqrt())
        u=1-z
        return z**3*(1+9*u/11+18*u**2/143-2*u**3/143+9*u**4/2431)
    def bound(X):
        V=X*Mat([[8*int(i==j)-2 for j in range(3)] for i in range(3)])*X.transpose()
        m=(sum(V[i,i] for i in range(3))+sum(V.entries()))/12
        v= -m*m
        for a in product(range(3),repeat=4):
            w=Q(1,360)
            for i in range(3):w*=factorial(a.count(i))
            v+=w*V[a[:2]]*V[a[2:]]
        assert v>=0
        q=max(min(V.entries()),Q(2,3))
        return F(d*m)+45*d*d*v/143*(2/(1+(1+d*q).sqrt()))**7
    tri=[np.eye(3,dtype=int)*4]
    for _ in range(2):
        tri=[np.array(tr) for a,b,c0 in tri for d0,e,f0 in [((a+b)//2,(b+c0)//2,(a+c0)//2)]
             for tr in [(a,d0,f0),(b,d0,e),(c0,e,f0),(d0,e,f0)]]
    assert len(tri)==16
    mean=sum(bound(Mat(X.tolist())/4) for X in tri)/16
    print('regular prefactor, kernel and overlap in millionths',c,mean,c*mean)
    assert c<52 and mean<Q(851,1000) and c*mean<Q(44042,1000)

def polycheck():
    H=li()
    v=bern_exact(H,[(Q(1,2),Q(1,2))]*3)[0,0,0]
    assert v<-Q(44358,1000)
    Y=bern_exact(H,[(Q(49,100),Q(51,100))]*3)
    der=max(abs(z) for z in np.diff(Y,axis=0).ravel())*12*50
    assert der<84
    print('triple value, derivative',float(v),float(der))
def check():
    regular()
    polycheck()
if __name__=='__main__':check()

