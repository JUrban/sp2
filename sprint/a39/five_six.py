"""Audit of the edge-discount calculation, using the facet radius as variable."""
from kernel import (Q, R, a, angle, decimal, eps, pi0, pi1, root, slope,
                    strip, top, triangle, U, validate)
import json
from pathlib import Path

params = {
    # Thresholds, cost constants and payments in millionths
    5: ('1.84','1.84','5.26','0.0061','8','6.8','11.3','0','0.504433263524814'),
    6: ('1.8908','1.94','3.79','0.0044','80','55','14.44','212','0.400308523006598')
}

def verify(n):
    H,J,K,e,p,mu,nu,correction,endpoint = map(decimal,params[n])
    eta = nu if n==5 else -mu/8
    h,N = n-1,n+1
    d0,b0,c0,a0 = a[n-3:n+1]
    k = Q(309,1000)
    validate(n,K,e,k)
    assert a0<H<=J<=top[n] and b0<R[n]<H and 0<p<10**6
    assert min(mu,nu)>0 and correction>=0 and eta<=nu
    assert mu+eta*h*h*(H-b0)>0

    def cost(x,y):
        t,T = 1-y/2,1-x/2
        u = (1-h*t)/2
        bmax = U(U(y))
        Fmax = h*h*(bmax-b0)
        r,v = h*h*(y-b0), 2*h*h*(2-y)
        assert 0<Fmax<r
        # Maximize the concave majorant only through Fmax.
        def phi(f):
            M,N2 = mu+nu*f,(K-1)*(mu+eta*f)
            return M+N2-(1+v/(r-f))*(M*e+N2*k)
        linear = nu*(1-e)+(K-1)*eta*(1-k)
        rem = v*(e*(mu+nu*r)+k*(K-1)*(mu+eta*r))
        assert rem>0
        def deriv(f):
            return linear-rem/(r-f)**2
        at = min(Fmax,max(Q(0),r-root(rem/linear))) if linear>0 else Q(0)
        cap = max(Q(0),*(phi(at)+deriv(at)*(z-at) for z in (0,Fmax)))
        rho = min(1,Q(1457,250)*t)
        assert (Q(1457,250)-3)**2<8
        trace_min = Q(n*n,N)/y
        trace_max = (N*u/(t*(1+N*(u-t)))-1/(N*T))/2
        assert trace_min<=trace_max
        base = max((rho*cap-mu*(1-n*e))*D/2 for D in (trace_min,trace_max))
        base += cap*(1-rho)*n/(4*N*t)

        # Minimize the hinge term by locating the kink and two stationary points.
        A = (1-(h-1)*e)/(h*y)
        B = 1/(2*t)
        cut = 1/(2*T*(2*u-t))
        const = A*(h-1)**2
        maxedge = 4*(1-t/u)
        assert maxedge<min(r,4)
        rate = []
        splits = 160
        for index in range(splits):
            left,right = [maxedge*j/splits for j in (index,index+1)]
            if left>Fmax:
                # The cut remains valid even when no hinge contains this edge.
                # Use no discount here.
                w = Q(0)
            elif left>0 and deriv(left)<0 and cap>0:
                D = 4*bmax-4-left
                assert D>0
                bound = Fmax-max(0,left-2*h*(bmax-b0))**2/D
                assert bound>0
                w = min((cap-phi(left))/left,-deriv(left),cap/bound)
                assert w>=0
            else:
                w = Q(0)
            disc = 16*u**2-u*(4+right)*(T+2*u)
            upper = 2*u
            if disc>0:
                upper = min(upper,4*u*(T+2*u)/(4*u+root(disc)))
            assert upper>=2*t
            gain = (4-right)/8
            fast,slow = A+B+cut*gain, A+B
            pos = max(root(const/fast),min(T/gain,root(const/slow)))
            m = max(2*t,min(upper,pos))
            ratio = const/(m+eps)+slow*m+2*A*(h-1)-B+cut*max(0,m*gain-T)
            rate.append(nu*ratio+w*max(0,ratio))
        return base+max(-2*min(rate)*(1-N*z) for z in (t,T))

    # For q in [x,y], certify f(c) >= goal + g W_n(q,c).
    def test(x,y):
        goal = p+cost(x,y)
        if goal<=0:
            return 1
        if x<=R[n] or U(y)>x:
            return 0
        bmax = U(U(y))
        assert 40*(y-R[n])<=23*(y-d0)
        clip = min(1,(R[n]-d0)/(U(bmax)-d0))
        s = root((R[n]-d0)/(y-d0))
        bonus = 3*(1-1/(1+s+s*s))*clip*slope(n-2,bmax)/(2*(y-d0))
        assert bonus>=0
        def T(c):
            return slope(n-1,c)*(c-c0)

        def box(l,r):
            excess = min(T(l),T(r))
            b = b0+excess
            val = strip(n,min(b,R[n]),l,x)*(1+bonus*excess)-goal
            ratio = max(root(max(Q(0),1-r/x)),(2-y)/y)
            w = (1/ratio-n)/N
            return l,r,val,w

        parts = [box(c0,U(y))]
        for _ in range(100):
            lo,hi = Q(0),None
            low,high = None,None
            for i,(_,_,v,w) in enumerate(parts):
                if w<0 and v/w>lo:
                    lo,low = v/w,i
                elif w>0 and (hi is None or v/w<hi):
                    hi,high = v/w,i
                elif w==0 and v<0:
                    low,high = i,None
                    break
            else:
                if hi is None or lo<=hi:
                    assert lo>=0 and all(v>=lo*w for _,_,v,w in parts)
                    return len(parts)
            for i in sorted({low,high}-{None},reverse=True):
                l,r,_,_ = parts.pop(i)
                if (r-l)<Q(1,10**9):
                    return 0
                m = (l+r)/2
                parts.extend((box(l,m),box(m,r)))
        return 0

    def short(x,y,depth=0):
        assert depth<24 and a0<=x<y<=H, (n,float(x),float(y))
        num = test(x,y)
        if num:
            return 1,num
        m = (x+y)/2
        i,j = short(x,m,depth+1)
        k,l = short(m,y,depth+1)
        return i+k,j+l

    def transitions(q,P,l,r,i,j,depth=0):
        j=min(j,U(r))
        l=max(l,4/(4-i))
        if i>j or l>r:
            return 0
        assert depth<50 and r<q, (n,*(float(z) for z in (q,l,r,i,j)))
        F = h*h*(j-b0)
        A = [(mu+nu*f,(K-1)*(mu+eta*f)) for f in (0,F)]
        choices = [v/u for u,v in A]
        if eta<0:
            choices.append(root(-5*(K-1)*eta/(4*nu)))
        best = min(max((4*z*z*u+5*v)/(4*z+5)**2 for u,v in A) for z in choices)
        Z = (H-i)/(4-H-i)
        gap = angle(Z*Z/(1-Z*Z))[1]
        assert 0<gap<pi0/2
        delta = min(best,A[1][0]*gap/(pi0/2-gap))
        w = root((q-r)*max(l-j,(2-r)**2/r))
        beta = angle((q-r)/(r-i))[0]
        goal = p + P*(1/root(1-r/q)-n)/N + delta*(pi1-beta)/w
        if strip(n,min(i,R[n]),l,q)>=goal or triangle(n,(i,l,q),8)>=goal:
            return 1
        def part(*args):
            return transitions(q,P,*args,depth+1)
        if j-i>=r-l:
            m=(i+j)/2
            return part(l,r,i,m)+part(l,r,m,j)
        m=(l+r)/2
        return part(l,m,i,j)+part(m,r,i,j)

    z = U(H)
    assert strip(n,b0,c0,J)>p
    assert strip(n,b0,z,H)>p+correction*(1/(N*(1-J/2))-1)
    count = transitions(H,correction,c0,z,b0,U(z))
    if H<J:
        count += transitions(J,Q(0),c0,z,b0,U(z))
    print(n,'transition boxes',count,flush=True)
    print(n,'short intervals and boxes',short(a0,H),flush=True)

    external = Path(__file__).resolve().parents[2]/'flags'/'external'/str(n)
    data,_ = json.JSONDecoder().raw_decode((external/'endpoint.log').read_text())
    assert data['dimension']==n and data['status']=='PASS'
    assert decimal(data['radius_squared'])==R[n]
    loss = decimal(data['cap_loss'])
    volume = 8*pi0**2/15 if n==5 else pi0**3/6
    initial = Q(13,10)**5 if n==5 else R[n]**3
    assert 0<loss<initial*volume
    density = (1-p/10**6)/(initial-loss/volume)
    assert density<endpoint
    print(n,'exterior millionths',p,'strict endpoint',endpoint,
          'margin >=',int((endpoint-density)*10**21),'/ 10^21',flush=True)

if __name__=='__main__':
    for dim in (5,6):
        verify(dim)
