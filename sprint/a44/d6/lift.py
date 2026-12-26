"""Refined pair prices for three- and four-cliques."""
from cliques6 import *
import counts, joint
from paircheck import verify_box

def revised(a,cs,v,h,gamma):
    fs = [poly(6-j,d) for j,d in enumerate(cs)]
    assert a>=Q(146,1000)
    assert c(48)**2+ideal[1](a)>0
    assert c(38)*(1-ideal[2](a)/c(80))<Q(647,1000)
    assert c(80)**2<Q(647,1000)
    Y = []
    for j,f in enumerate(fs):
        lo,mid,hi = ideal[j](a),ideal[j](c(50)),[umax,vmax,wmax][j]
        assert ideal[j](umax)<=hi
        nonnegative(-f,-1,lo)
        nonnegative(1-f,lo,mid)
        nonnegative(f.derivative(),lo,hi)
        nonnegative([10,7,5][j]-f.derivative(),lo,hi)
        Y.append(f(ideal[j])-f(lo))
    c0,c1,c2=[Q(r[0],10**7) for r in cs]
    h0,h1,h2=[f(1) for f in fs]
    b1,b2 = c1*45-h1,c2*21-h2
    B = b1*b2-c2*110
    assert min(B,b1,b2)>0
    x,z = h/24,gamma/6
    D = [2*(x*B+z*b1),28*(x*b2+z),364*x]
    radial = 7*(10*D[0]+10*D[1]+13*D[2])+36*v*850
    gap = 756*(x*b2+z)+25*D[2]+36*v*91
    print('costs',a,float(radial),float(gap),flush=True)
    assert radial<6000 and gap<700
    W = sum(p*d for p,d in zip(Y,D))
    nonnegative(W,a,c(48))
    nonnegative(10-W,a,c(48))
    leaves=0
    N=(Q(2),near)
    for l,r,p in charges:
        l=max(a,l)
        r=min(c(48),r)
        if l>=r: continue
        leaves+=verify_box((N,N,(l,r)),0,0,(p+W+Q(9,1000))/10**6,Q(2))
    print('extra polynomial charge',a,leaves,'leaves',flush=True)
    gains=[]
    for n in (77,78,79):
        L=n*(b1*(n*c0-h0)-c1*506)
        K=n*(B*(n*c0-h0)-b2*c1*506)
        gains.append(x*K+z*L)
    print('combined gains',a,list(map(float,gains)),flush=True)
    return gains

def check():
    counts.check(with_slope=True)
    cs=[[5078435,21351314,41285600,49999510,36827412,17294161,0,0,0,3091365],
        [7738603,23324527,26227545,14036083],
        [10421121,25325565,21355079,6462827]]
    low = revised(c(15),cs,v,h,Q(23,1000))
    assert all(x>y for x,y in zip(low,[455,552,651]))
    cs=[[5065543,21277864,41101258,49702400,36553490,17124320,0,0,0,3038072],
        [7718170,23188716,26000600,13817455],
        [10372184,25132524,21082246,6330308]]
    high = revised(Q(146,1000),cs,v_star,h_star,Q(232,10000))
    assert all(x>y for x,y in zip(high,[462,559,c(65844)]))
    joint.check(witness/'joint11.json',Q(18,100000),c(256208))
    common = min(4178-270,1475+4*1325-2400,
                 Q(1399+4178,2)-90+1727,
                 1475+2*1325-1200+1727,
                 1399+1933+455,1399+2038+552)
    for target,lower,ceil1,ceil2,last in [
            (3600,12911892144812513,400228930205722,400196911891305,
             365+2557+651+3081*Q(9,1000)),
            (Q(36138,10),12911905944812513,400228502448638,400196484168442,
             c(36556+256208+65844)+3081*Q(9,1000))]:
        assert min(common,last)>target
        V=arb.pi()**3/6
        C=R2**3*V-loss+Q(target)/10**6
        assert C>arb(Q(lower,10**15))
        assert V/C<arb(Q(ceil1,10**15))
        assert V/C*Q(12499,12500)<arb(Q(ceil2,10**15))
        print('degree 11',target,C,V/C,V/C*Q(12499,12500),flush=True)
    print('PASS degree 11 supplement')

if __name__=='__main__':
    check()
