"""Checked O(1/n) tail, using the degree-five comparison up through 6000."""
from tail import box,test,red,arb,ctx

Z=box('.11','.119')
U=box('.0005','.005')
W=box(0,arb(1)/6000)
D=box('-.00167','.00167')
B=arb('.5')

def ratio(z,u,d,w):
    # Return b_{l+2}/b_l and its logarithmic derivative, with u'=-1/2.
    r=((1+2*w/(B+z))*(1-w/(z+2*w))/(1-4*d*d/((z+2*w)*(z+2*w)))
       *(1-4*d*d/((1+z)*(1+z)))/(1+w/(1+z))*(1+z+u)/(B+z+u+w)*u/(B+u-w))
    dr=(1/(B+z+2*w)-1/(B+z)+1/(z+w)+1/(z+2*w)-1/(1+z)-1/(1+z+w)
         +B/(1+z+u)-B/(B+z+u+w)-B/u+B/(B+u-w))
    for x in [d,-d]:
        dr+=B/(B+z/2+x)-B/(z/2+x+w)
    return r,dr


def weights(z,u,d,w):
    def a(z): return z/(1+2*z-2*w)
    def b(z): return (1+z)/(1+2*z+2*w)
    def A(z): return 1/z-2/(1+2*z-2*w)
    def B(z): return 1/(1+z)-2/(1+2*z+2*w)
    r,j=ratio(z,u,d,w)
    r0,j0=ratio(z-2*w,u+w,d,w)
    minus=a(z)*a(z-w)/r0
    plus=b(z)*b(z+w)*r
    middle1=a(z)*b(z-w)
    middle2=b(z)*a(z+w)
    value=minus+plus+middle1+middle2
    deriv=(minus*(A(z)+A(z-w)-j0)+plus*(B(z)+B(z+w)+j)
           +middle1*(A(z)+B(z-w))+middle2*(B(z)+A(z+w)))
    return value,minus,plus,deriv


def central(z,u,d,w):
    value,minus,plus,_=weights(z,u,d,w)
    segment=box(0,1)*w
    dl=weights(z-2*segment,u+segment,d,w)[3]
    dr=weights(z+2*segment,u-segment,d,w)[3]
    C=340+2*(plus*dr-minus*dl)
    return C>0 or ((1-value)*(1-value) + w*C)>0


def middle():
    count=[0]
    def visit(z,u,w,depth=0):
        if central(z,u,D,w):
            count[0]+=1
            return
        assert depth<32,(z,u,w)
        # Heuristic choice of dimension for each bisection.
        spans=[float(z.rad())*.06,float(u.rad()),float(w.rad())]
        index=spans.index(max(spans))
        a=[z,u,w]
        t=a[index]
        for x in [box(t.lower(),t.mid()),box(t.mid(),t.upper())]:
            a[index]=x
            visit(*a,depth+1)
    visit(Z,U,W)
    print('PASS middle boxes',count[0],flush=True)


def other():
    G=[arb(1),0,arb(-2),0,arb(1)]
    G2=[arb('1.034'),0,arb(-2),0,arb(1)]
    H=[arb(2),0,arb(-2),0,arb(1)]
    for N in [4,8]:
        for i in range(N):
            p=box(arb('.06')+arb('.00125')*i/N,arb('.06')+arb('.00125')*(i+1)/N)
            for j in range(N):
                s=box(arb('.435')+arb('.02')*j/N,arb('.435')+arb('.02')*(j+1)/N)
                if N==4:
                    # Binary endpoints are chosen to overlap the decimal boundaries.
                    assert test(p,s,box(0,'.0001'),G,6,((0.,.00200001),(.00499999,.0625))) is None
                    assert test(p,s,W,G2,6,((0.,.00225001),(.00399999,.0625))) is None
                else:
                    assert 1/red(p,s,W,H)-1>arb('.287')
    print('PASS off-center ranges and constant terms',flush=True)


def constants():
    # Coordinates on the two central strips.
    for lo,hi,b in [('.00225','.004',6000),('.002','.005',10000)]:
        assert 2*arb('.06125')+arb(3)/b-2*arb(lo)<arb('.119')
        assert arb(lo)-(arb(5)/b+arb(1)/300)/2>arb('.00008')
    assert arb(1)/600<arb('.00167')
    # The small-u case needs only W_-(z) W(z-2w).
    u=box('.00008','.0005')
    assert weights(Z-2*W,u+W,D,W)[0]>2
    assert weights(Z,u,D,W)[2]<arb('.01')
    # Truncated p growth bound.
    a,b=arb('.0508'),arb('.055')
    x=arb('.06')-arb(1)/300
    assert x/(1+2*x)>a
    assert arb('.06125')/(1+2*arb('.06125')-arb(2)/6000)<b
    s=arb('.455')
    extra=arb('.0056')
    assert b/(2+arb('.435')/b)<extra
    q=(s+2*b)/a
    prod=q/6
    assert prod<3
    for j in range(3,7):
        q=(s+(extra if j==3 else 0)-(1-b)/q)/a
        prod*=q/6
        assert prod<3
    assert q<6 and (s-(1-b)/6)/a<6
    # Residual geometric comparison.
    r=arb('.075')
    x,z,w=arb('.005'),arb('.119'),arb(1)/6000
    assert (B+x+z)*x/((1+x+z-w)*(B+x-w))<r*r
    T=b/r+r
    loss=(s+r)*(T+s)*(T*T+2)*(1+r)**2/(r*r)
    assert loss*3/6<200
    assert 200*arb('.45')**20*6300<1
    assert arb(342)/(4*arb('.287'))<300
    print('PASS interval geometry, growth and residual constants')


if __name__=='__main__':
    constants()
    other()
    middle()
    print('PASS 300/n endpoint comparison')
