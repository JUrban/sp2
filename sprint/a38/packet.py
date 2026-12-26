"""Directed audit of the earlier five-point estimates via scalar inequalities."""
from check import (Q, m, N, root, lo, hi, upper_entropy, lower_entropy, cap,
                   caps, q as gap_hi)


def quantities(D):
    t = 1/D
    s = root(1+D*D)
    c = (D-t)/4
    return t, c, s


def matrix_grid(left,right,params,depth=0):
    # Subscripts 0 and 1 denote lower and upper bounds.
    assert depth < 40
    noise, Cmin, bmin, ratio, short, tail, corner = params
    t1,C0,S0 = quantities(left)
    t0,C1,S1 = quantities(right)
    h0,h1 = S0/4, (S1+Q("1e-30"))/4
    l0,l1 = 1/(right+4*h1),1/(left+4*h0)
    k0,k1 = 2*h0-C0,2*h1-C1
    r0,r1 = C0/(2*h1-C1),C1/(2*h0-C0)
    f0=f1=b0=b1=Q(0)
    if noise is None:  # Astra 33's prescribed beta
        b0=b1=bmin
        assert bmin > k1
        f0=(1+(bmin-k1)/(C1*r1))/2
        f1=(1+(bmin-k0)/(C0*r0))/2
    else:
        f0=f1=1/(1+noise)
        b0=k0+(2*f0-1)*C0*C0/k1
        b1=k1+(2*f1-1)*C1*C1/k0
    ok=(0 < l0 <= l1 < t0 <= t1 < 1 and C0>Cmin and 0<r0<=r1<1
        and b0>=bmin and b1/h0**2<ratio and Q(".5")<f0<=f1<=1
        and C0+Q("1.25")*(t0*t0+l0*l0)/4>tail)
    if ok:
        pos=2*(1-r1*(1-f0))**2-(1-r0)**2
        neg=2*(1+r0*(1-f1))**2-(1+r1)**2
        negmax=2*(1+r1*(1-f0))**2-(1+r0)**2
        ok=(pos>0>negmax and
            pos*h0**2*short + neg*Q(".51")/4 > corner*b1**2)
    if ok:
        d=1-k1*f0/(2*(2*f0-1))
        ok=d>0
    if ok:
        a=t1*l1/(t1+l1)
        b=2*f1*h1*(t1+l1)/b0
        u=l0/(t1+l0)
        A=1-a*(2+1/d)
        B=1-b*(u*u+(1-u)**2+(Q(".5")-u)**2/d)
        cross=a*b*(Q(".5")-u)**2*(2+1/d)**2
        ok=(0 < u < Q(".5") and A>0 and A*B>cross)
    if ok:
        return 1
    mid=(left+right)/2
    return (matrix_grid(left,mid,params,depth+1)
            +matrix_grid(mid,right,params,depth+1))


def delta_zero(x,gap):
    assert Q(".337")<=x<=Q(".67")
    c=1-gap/(2*x)
    assert 0<c<Q(".6")
    uhi=(1/root(1-c*c)-1)/2
    return 2*upper_entropy(uhi)+Q("1e-7")-1-lo(x)


def classical_caps(start,gap,k,limit,cost):
    assert limit*k<=1
    x=start
    count=0
    while x<limit:
        err=delta_zero(x,gap)
        end=limit
        for _ in range(32):
            z=k*end
            if err-(z-1-hi(z)) < lo(k)-cost:
                break
            end=(end+x)/2
        else:
            raise ValueError((x,end))
        x=end
        count+=1
        assert count<100
    return count


one=[
    caps[0],caps[1],
    (".48",".016462",(".040987519",),(".005",)),
    (".56",".005809",(".064914819",),(".005",)),
    (".63",".002723",(".086496613",),(".005",)),
    (".663",".002236",(".096697970",),(".005",)),
    (".68",".0021376",(".101942922",),(".005",)),
    (".6878",".0021209",(".104345765",),(".005",)),
    (".69",".0021191",(".105023013",),(".005",))]


def one_row_caps(Cmin,bmin,ratio):
    data=list(map(cap,one))
    threshold=lo(bmin/ratio)-Q("1.5e-6")
    for (x,delta),(end,_) in zip(data,data[1:]):
        z=bmin*end
        assert x<end and z<1
        assert delta-(z-1-hi(z))<threshold, x
        if x<Q(".65"):
            assert delta+1+hi(end)-Cmin*end < -Q("5e-5")
    assert data[-1][1]<threshold
    return len(data)


def check(name, d0,d1,gap,noise,Cmin,bmin,ratio,short,tail,corner):
    d0,d1,gap,Cmin,bmin,short,tail,corner=map(
        Q,(d0,d1,gap,Cmin,bmin,short,tail,corner))
    noise=Q(noise) if noise is not None else None
    ratio=Q(ratio) if ratio else bmin*16/(1+d0*d0)+Q("1e-7")
    assert 4*Q(".15")<gap and Cmin>Q(".9")
    assert (corner-Q(".34" if noise is None else ".337"))*bmin**2>Q(".0004")
    t,_,s0=quantities(d0)
    l=1/(d0+s0)
    x=Q("1.25")
    assert x*t<1 and x*Q(".51")+lo(tail*(1-x*t)*(1-x*l))>Q(".001")
    assert 2+lo(".7")>Q(".001")
    n=matrix_grid(d0,d1,(noise,Cmin,bmin,ratio,short,tail,corner))
    assert 1+hi(".337")+delta_zero(Q(".337"),gap)<Cmin*Q(".15")-Q(".0001")
    if name=="one_row":
        assert gap==gap_hi and short==Q(".65")
        r=one_row_caps(Cmin,bmin,ratio)
    else:
        r=classical_caps(Q(".337"),gap,Cmin,short,Q(".0001" if noise is None else ".00005"))
        margin=Q(".00022" if noise==0 else ".0000015")
        r+=classical_caps(Q(".34" if noise is None else ".337"),gap,bmin,1/bmin,hi(ratio)+margin)
    print(name,gap,"D intervals",n,"cap checks",r)


if __name__=="__main__":
    assert upper_entropy(Q("2e-9"))<Q("4.3e-8")
    assert 2+root(Q(5))+Q("1e-30")<Q("4.237")
    assert (root(1+Q("4.237")**2)+Q("1e-30"))*Q("3.17")/4+Q(".51")<5
    assert hi(2000*m*m)<Q("1e-7")*m
    assert hi(10**20*N*N)<Q("1e-9")*m
    assert hi(4000*6+16)<m*Q("5e-7")
    assert 7*(40*m+3)+2<m*m
    check("one_row","3.87737","3.891",".6366197",".364",".90486","1.445196",
          "1.4421321",".65",".9306",".3377")
    check("duplicate","3.891","4.237",".6366","0",".90849","1.8504",
          "1.83438",".67",".934",".3377")
    check("correlate","3.88832","4.237",".6366197",".098",".90778","1.7152700",
          "1.7026036",".669",".9334",".3377")
    for d,g in (("3.8884",".6366"),("3.88832",".6366197")):
        check("noise",d,"4.237",g,None,".9077","1.7152",None,".668",".933",".3405")
