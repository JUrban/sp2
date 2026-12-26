"""Uniform quintic multiplier checks via dimension n+2 linearization."""
from flint import arb,ctx
if not __debug__: raise RuntimeError('Enable assertions')
ctx.prec=128


def box(x,y):
    return arb(x).union(arb(y))


def factors(p,s,w,G,J=6):
    """G F = R V. V >= tail list in C basis."""
    def A(j):
        def a(x,y): return (x+(j+1)*y)/(1+2*x+2*j*y)
        lo,hi=(w.lower(),w.upper()) if j>=-1 else (w.upper(),w.lower())
        return box(a(p.lower(),lo),a(p.upper(),hi))
    def B(j): return 1-A(j)
    R={-2:1,-1:2,0:1}
    V={}
    z=G[-1]
    for g in G[-2::-1]:
        T={}
        for i,v in V.items():
            T[i+1]=T.get(i+1,0)+A(i)*v
            T[i-1]=T.get(i-1,0)+B(i)*v
        for i,v in R.items(): T[i]=T.get(i,0)+v*z
        z=z*s+g
        V=T
    assert z>0
    a=1/A(-1)
    V[-1]+=z*a
    q=(2/a+s)/A(-2)
    a=a*q
    V[-2]+=z*a
    for j in range(-2,-J,-1):
        q=(R.get(j,0)/a+s-B(j+1)/q)/A(j-1)
        if not q>0:
            return None
        a=a*q
        V[j-1]=V.get(j-1,0)+z*a
    return V


def terms(V,b):
    H=max(V)
    out={}
    for i,weight in enumerate([1,2,1]):
        for j,c in V.items():
            d=H-b-j+i
            if d%2==0:
                t=d//2
                a=abs(i+j)
                out[t,a]=out.get((t,a),0)+weight*c
    return out


def test(p,s,w,G,J=6,ranges=((0.,.0625),),cutoff=20):
    V=factors(p,s,w,G,J)
    if V is None:return (0,"recurrence")
    H=max(V)
    for b in [0,1]:
        e=(H-b)%2
        C=terms(V,b)
        dmax=max(t for t,a in C)
        am=max(a for t,a in C)
        def check(y,z,l=None):
            def factor(u,v,w): return (arb('.5')+u+v)*u/((1+u+v-w)*(arb('.5')+u-w))
            X=[]
            for j in range(dmax):
                u=(y-j*w).max(0)
                X.append(box(factor(u.lower(),z.lower(),w.lower()),factor(u.upper(),z.upper(),w.upper())))
            Y={e:arb(1)}
            for a in range(e,am,2):
                if l is None:
                    if z > arb('.01'):
                        r=1-(2*a+2)*w*(1-2*w)/((z+(a+2)*w)*(1+z-(a+2)*w))
                    else:
                        r=box(arb(cutoff-a)/(cutoff+a+2),1)
                elif l<a+2:
                    r=arb(0)
                else:
                    r=(l-a)*(1+(l+a)*w)/((l+a+2)*(1+(l-a-2)*w))
                Y[a+2]=Y[a]*r
            B=[arb(0)]*(dmax+1)
            for (t,a),c in C.items():B[t]+=Y[a]*c
            val=B[-1]
            for j in range(dmax-1,-1,-1):val=B[j]+X[j]*val
            return val
        for l in range(e,cutoff,2):
            y=p+(H-b-l)*w/2
            val=check(y,l*w,l)
            if not val>0: return (b,'low',l,val)
        def recur(lo,hi,depth):
            y=box(lo,hi)
            z=(2*p+(H-b)*w-2*y).max(0)
            val=check(y,z)
            if val>0: return
            if depth==0: return b,lo,hi,val
            mid=(lo+hi)/2
            return recur(lo,mid,depth-1) or recur(mid,hi,depth-1)
        for lo,hi in ranges:
            failure=recur(lo,hi,16)
            if failure:return failure


def red(p,s,w,G):
    # Return G(1) F_0/(GF)_0
    M=len(G)-1
    K=(1+2*p-w)*(1+p-2*w)/((1-w)*(1+2*p-2*w))
    Km=p*(1+2*p-3*w)/((1-w)*(1+2*p-2*w))
    f=2*(K+Km)/(1-s)
    h=[arb(1)]
    for j in range(M):
        a=p-j*w
        h.append(h[-1]*(1+2*a-4*w)*a/((1+2*a-2*w)*(1+a-3*w)))
    # apply Horner for G(t)=(t-s)P(t)+G(s)
    start={i: arb(0) if i>0 else arb(1) if i==0 else arb(2) for i in range(-2*M,2*M+1)}
    H={i:arb(0) for i in start}
    z=G[-1]
    for g in G[-2::-1]:
        C={}
        for i in H:
            if i-1 in H and i+1 in H:
                a=p+i*w
                C[i]=(a*H[i-1]+(1+a-2*w)*H[i+1])/(1+2*a-2*w)+z*start[i]
        H=C
        z=z*s+g
    x=H[0]+2*sum(H[-j]*h[j] for j in range(1,M))+2*H[-M]*(Km-sum(h[1:M]))
    assert z*f+x>0
    return sum(G)*f/(z*f+x)

G=[arb(x)/10000 for x in [14071,13142,-26802,-24544,13703,12271]]
def uniform():
    from verify import positive,arb_poly
    P=arb_poly(G)
    assert P(arb(1))>0
    assert positive(P,arb(-1),arb('.455'))
    assert positive(-P.derivative(),arb('.430'),arb('.46'))
    c=arb(".565")/4095
    assert arb(".435")-24*c*(1+arb(24)/(2*4095*(1-arb(8)/4095)))>arb(".43")
    assert arb(".455")+4*c<arb(".46")
    assert arb(".06125")+arb(2)/4096<arb(".0625")
    boxes=[(arb('.06'),arb('.06125')),(arb('.435'),arb('.455')),(arb(0),arb(1)/4096)]
    counts=[0]*7
    def certify(boxes,depth):
        p,s,w=[box(*r) for r in boxes]
        if red(p,s,w,G)<arb('.2') and test(p,s,w,G,7) is None:
            counts[depth]+=1
            return
        assert depth<6, (p,s,w,red(p,s,w,G),test(p,s,w,G,7))
        def split(b):
            if len(b)==3:
                certify(b,depth+1)
                return
            a,z=boxes[len(b)]
            m=(a+z)/2
            split(b+[(a,m)])
            split(b+[(m,z)])
        split([])
    certify(boxes,0)
    print('PASS tail boxes',counts)
if __name__=='__main__':uniform()
