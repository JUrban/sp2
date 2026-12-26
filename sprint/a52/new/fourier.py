"""Bound the Laplace transform on all vertical lines by integer intervals."""
from spec import I,upper,hull,log,sq,half,mod,pi,factors,d,lam,lines

m=I(5*10**10)
P=factors(m)


def line(beta):
    # Terms t/2 * log(x+(y-v)^2), with both signs of v.
    yield d-1-2*d*sum(w for _,_,w in P),sq(beta),I(0)
    yield -d,sq(beta+2*lam),I(0)
    for a,B,w in P:
        x=a-half
        factor=lam/(sq(x)+B)
        s=sq(beta-x*factor)
        z=B.sqrt()*factor
        yield d*w,s,z
        yield d*w,s,-z


def cover(B,terms,l=I(0),h=I(6),depth=0):
    t=(l+h)/2
    r=(h-l)/2
    y=hull(l,h)
    val=der=err=I(0)
    for coeff,x,v in terms:
        dist=x+sq(y-v)
        if coeff>0 and not dist>sq(r):
            val+=coeff*log(upper(dist))
            continue
        if not dist>0:break
        q=x+sq(t-v)
        val+=coeff*log(q)
        der+=coeff*(t-v)/q
        err+=mod(coeff)/dist
    else:
        if val/2+mod(der)*r+err*sq(r)/2<B:
            return 1
    assert depth<36
    return cover(B,terms,l,t,depth+1)+cover(B,terms,t,h,depth+1)


def tail():
    # For beta=1/R, R >=6, rescale to R*w=1+i*y.
    for j in range(40):
        l=I(j)/10
        h=I(j+1)/10
        t=half+lam*6/(1+sq(h))
        F=-log(2*t)
        for a,b,w in P:
            F+=w*log((sq(t-a)+b)/(sq(half-a)+b))
        assert d*F-log(1+sq(l))/2<log(I('.28'))
    assert 1/I(17).sqrt()<I('.28')
    print("Tail bound passes",flush=True)


if __name__=='__main__':
    tail()
    for i,(beta,B,l,h) in enumerate(lines):
        assert beta>0 and B>-log(6)
        print("Line",i+1,cover(B,list(line(beta))),flush=True)
