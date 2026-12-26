"""Directed substitutions into the pre-existing contour theorem."""
from check import Q, m, hi, root, q, cap

pi0,pi1=map(Q,("3.14159265358","3.14159265360"))  # Machin check in check.py


def exp_bound(x):
    assert 0<x<15
    a=b=Q(1)
    for k in range(1,63):
        a *= x/k
        b += a
    return b, b+a/3


def slit(y,c,d,gap):
    y,c,d,gap=map(Q,(y,c,d,gap))
    a=exp_bound(pi0*y)[0]
    b=exp_bound(pi1*y)[1]
    assert a>108000 and 2*y<a and pi1/2+2*pi1*y*y<a
    x=(y+1/(2*b))/(1-2*y/b)
    assert x-1/(4*x)>d
    assert 1/pi1-Q("1.025")*y*y/a>c
    A0=a/2
    A1=(b+1/a)/2
    assert c/A0<Q("6e-6")
    # Round outward for subsequent operations.
    step=10**22
    low=Q((step*pi0*c/(2*A1*A1))//1,step)
    high=Q((step*pi1*c/(2*A0*A0))//1+1,step)
    assert 0<low<=high<Q("2e-10")
    assert 2*(1-high)/pi1>gap
    return low, high


def localized(y,c,d,gap,targets):
    low, high=slit(y,c,d,gap)
    r=root(high)+Q("1e-30")
    assert 20462*high<root(low) and Q(".036")+36000*r<1
    assert m*low*root(low)>Q("1e8")
    if Q(d)==Q("3.87737"):
        assert m*low*root(low)>Q("2e8")
        assert r<Q("6e-6") and m*low**2>1246
    for M, goal in zip((m,500*m),targets):
        tau=M*low**2
        eta=71*r+(17+hi(tau)/2)/tau
        assert eta<Q(".046") and tau>446
        if Q(d)==Q("3.87737"):
            assert eta<Q(".017")
        assert (1-eta)*low/(2*hi(2))>Q(goal)
    print("Localized ray and gains:",d)


def earlier(y,c,d,gap,M,goal):
    low, high=slit(y,c,d,gap)
    M=Q(M)
    assert M*low**2*root(low)>hi(M)
    assert (1-100*(root(high)+Q("1e-30")))*low/(2*hi(2))>Q(goal)
    print("Earlier ray and gain:",d)


def three_rows():
    data=[
        (".75",".00036",(".13959319",".0018161131",".00002014688"),
         (".01520530034",".00020930604",".000001031069")),
        (".88",".000066",(".20113549",".00448306356",".00007197382"),
         (".028590356",".00064798786",".000003910437")),
        (".901",".000051",(".21147674",".00503416772",".00008391351"),
         (".0310819049",".00074552621",".000004580761")),
        (".907",".0000473",(".21444776",".00519697728",".00008748485"),
         (".03180780246",".00077459872",".000004781382"))]
    table=list(map(cap,data))
    for (x,delta),(end,_) in zip(table,table[1:]):
        z=Q("1.0964")*end
        assert x<end and z<1
        assert delta-(z-1-hi(z))<Q(".0000473")
    for d,g in (("3.87318",".6366197"),("3.87331",".6366")):
        d=Q(d)
        h=root(1+d*d)/4
        c=(d-1/d)/4
        k=2*h-c
        assert c>Q(".90") and Q("1.0963")<k and k+Q("1e-30")<Q("1.0964")
        assert hi(k/h)+Q("1e-15")<Q(".092")
        assert (1/d+1/(d+4*h))/(4*h*k)<Q(".089")
        assert -hi(1/h)>Q(".0000474")+hi(q/Q(g))
    print("Three-row cap comparison passed.")


if __name__=="__main__":
    localized("3.940677",".318243","3.87737",q,("2.5034e-11","2.5453e-11"))
    localized("3.95146",".318","3.88832",q,("2.332e-11","2.3768e-11"))
    localized("3.94512",".318","3.88175",q,("2.4303e-11","2.4734e-11"))
    localized("3.93656",".318","3.87318",q,("2.5691e-11","2.6100e-11"))
    earlier("3.951457",".318244","3.88832",q,"1.05e28","2.3784e-11")
    earlier("3.9541",".318","3.891",".6366","1.08e28","2.3374e-11")
    three_rows()
