"""Small dimensions with padded graph labels, and the two large tails."""
from bridge import root,endpoint,A,ctx,gamma,targets
import sys
sys.path.insert(0,str(root.parent/"a57/strong"))
from tiny import trial,relax
ctx.prec=160


def test(n,cost):
    r=A(n).root(3)
    y=A(n).log()/r
    x=(n*gamma+cost)/r
    return [x,x+y/8,x+y/3]


def small():
    worst=[(0,0)]*3
    steps=[0]*3
    log2=A(2).log()
    for n in range(1,3000):
        best=test(n,A(0).min((A(n+2)/2).log()-n*log2/2))
        used=0
        if n>=90:
            k,v=trial(n)
            for i in [1,2]:
                if all(x<y for x,y in zip(best,targets)):break
                if i==2:k,v=relax(n,k,v)
                assert v and type(k) is int and all(
                    all(type(u) is int for u in (x,y,z)) and x>=k>=y>=0 and z>0
                    for (x,y),z in v.items())
                # Pad the two-row diagram to three rows by appending zeros.
                lp,q=endpoint(n,k,0,{(x,y,0):z for (x,y),z in v.items()})
                s=q-2*(1-q)/n
                assert 0<s<1
                if n<1000:
                    gain=1-(2*s-1).max(A(0))**n
                else:
                    assert 3*(3+max(x+y for x,y in v))<=n-6
                    gain=A("1.88")
                B=lp+A(n)/2*((1-s)/2).log()+(A(n+2)/(2*gain)).log()
                best=[a.min(b) for a,b in zip(best,test(n,B))]
                used=i
        steps[used]+=1
        for j,(x,z) in enumerate(zip(best,targets)):
            assert x<z,(n,x,z)
            worst[j]=max(worst[j],(float(x.upper()),n))
    print("first successful trial counts",steps)
    print("small maxima",worst)


def large():
    # The conservative constants independently verified in ../graph/scaled.py
    samples=[
        (10**8,".604400505310","2.760038","27.167"),
        (5*10**8,".604400536864","2.760032","32.374"),
        (25*10**8,".60440054271398","2.760032","37.547"),
        (10**10,".60440054392513","2.760032","43.080"),
    ]
    ends=[x[0] for x in samples[1:]]+[2*10**12]
    for (n,r,c,b),end in zip(samples,ends,strict=True):
        eps=gamma-A(r)*A(2).log()
        assert 6*n*eps>1
        for j in (n,end):
            upper=[A(c)+(eps*j+A(b)+a*A(j).log())/A(j).root(3)
                   for a in (A(0),A(1)/8,A(1)/3)]
            assert all(x<y for x,y in zip(upper,targets))
            print(n,j,*[float(x.upper()) for x in upper])
    # a55/product.md, classical row only, m>=10^12.
    pi=A.pi()
    b=pi*A(".31368981")/(2*(pi*A("2.18727")).cosh()**2)
    tau=b*b*10**12
    eta=A("3.65")*b.sqrt()+112*b+(A("3.35")+tau.log()/2)/tau
    gain=(1-eta)*b/(2*A(2).log())
    print("tau, eta and bit gain",tau,eta,gain)
    assert tau>A("4.45") and 0<eta<A(".94") and gain>A(".00000012418")
    # Alternative using the elementary bank and the same classical packet.
    y=A("2.18727")
    t=(-pi*y).exp()
    c=(1+t*t)*(1/pi-(y+1/(3*pi))*t*t/3
               -(1+t*t).log()/(4*t)+(1-2*y*t).log()/(2*t)+y)
    x=(y+t/2)/(1-2*y*t)
    ratio=x-1/(4*x)
    assert c>A(".313") and ratio>A("2.084")
    b=pi*A(".313")/(2*(pi*y).cosh()**2)
    tau=b*b*10**12
    eta=A("3.65")*b.sqrt()+112*b+(A("3.35")+tau.log()/2)/tau
    assert tau>A("4.45") and 0<eta<A(".94") and 2/pi*(1-b)>A(".6366")
    print("elementary bank lower, ratio, tau and eta",c,ratio,tau,eta)
    assert A(2*10**12).log()<A(2*10**12).root(3)


if __name__=="__main__":
    large()
    small()
