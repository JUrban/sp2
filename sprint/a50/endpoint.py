"""One translated vector for the entire tail. All final estimates use Arb."""
from check import A,H,R,ctx
from fractions import Fraction
from itertools import product
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'lead'/'paths'))

def graph_rows():
    L=5238
    for j in range(24,63):
        hi=round(L-3.5*j)
        trim=2 if j==24 else int(j<=28 or j==62 or j%4==3)
        yield j,hi-105,hi-trim

def witness():
    """Untrusted proposal. Verification uses only the resulting integers."""
    import fast
    n,k=28050,555
    rows=list(graph_rows())
    s=Fraction('0.62447229')
    trial=fast.propose(s,*fast.setup(n,k,rows))
    points=[(i,j) for j,a,b in rows for i in range(a,b+1)]
    assert len(trial)==len(points)
    return {(i-5058,j-43):v for (i,j),v in zip(points,trial) if v>0}

half=R(1)/2
corners=list(product([-half,half],repeat=3))
def factors(i,j,k,d):
    """Return V^2 numerator and three denominator factors for V."""
    if d:
        return A(j)*(k-j)**2*(1+k+j)**2, (1+2*j,i-j,1+i+j)
    return A(i)*(i-k)**2*(1+i+k)**2, (1+2*i,i-j,1+i+j)

def cert(n,v,origin=(5058,43,555),verbose=True):
    assert n>=1000
    m=R(n-5)
    a,c,b=[(R(q)+d)/m for q,d in zip(origin,(3*half,half,1))]
    norm=sum(r*r for r in v.values())
    assert norm>0
    box=R(0,half)
    T=R(half/m,half/m)
    K=b+T*(-1+box)
    dk=(H(b-3*half/m)-H(b))*m/(3*half)
    cost=[R(0) for _ in corners]
    ray=[R(0) for _ in range(9)]
    ref=R(0)
    slope=R(0)
    for (x,z),r in v.items():
        assert type(x)==type(z)==type(r)==int and r>0
        I=a+T*(x-3*half+box)
        J=c+T*(z-half+box)
        assert I>K>J>0 and 3*(I+J+T)<1+T
        W=(1+2*I)*(1+I)**2*(1+2*J)
        W*=(1+I)*(1+J)/(1+K)
        W/=((1+2*K/(1+2*T))*(1+K/(1+T)))
        W*=1-A(J)/((I+T)*(I+1+2*T))
        W*=(A(K)/(2*R.pi()*A(I)*(1+J))).sqrt()
        W*=((1+1/K)/(12*m)).exp()
        I0=a+(x-3*half)/m
        J0=c+(z-half)/m
        hi,hj=(1/I0).log1p(),(1/J0).log1p()
        u=H(I0)+H(J0)-H(b)
        s=u-(hi*(x-3*half)+hj*(z-half))/m
        s+=((J0+half/m)/c).log().upper().max(R(0))/(2*m)
        slope=slope.max(s.upper())
        w=r*W.upper().sqrt()
        for h,(dx,dz,dk1) in enumerate(corners):
            exponent=m*u+hi*dx+hj*dz+dk*(dk1-1)-(J0+dz/m).log()/2
            cost[h]+=w*(exponent/2).exp()
        for d in (0,1):
            if (x+1-d,z+d) not in v:continue
            X=a+(x+(1-d)*half)/m
            Z=c+(z+d*half)/m
            num,den=factors(X,Z,b,d)
            assert num>0 and all(l>0 for l in den)
            w=R(2*r*v[x+1-d,z+d])/norm*num.sqrt()/den[0]/den[1]/den[2]
            ref+=w
            for h,(dx,dz,dk1) in enumerate(corners+[(None,None,None)]):
                i,j,k=(a,c,b) if h==8 else (X+dx/m,Z+dz/m,b+dk1/m)
                assert i>k>j>0
                nu,de=factors(i,j,k,d)
                ray[h]+=w*(1+(nu/num).log()/2-sum(q/p-1 for q,p in zip(de,den)))
    assert 0<ref<1
    base=(R(3)/5)*R(2).log()+((1-ref)/2).log()/2
    L=2*(1-ref)
    tail=slope+base+1/R(n+2)-(ray[-1]-ref)/L
    bounds=[]
    for h in range(8):
        limit=tail+5*(ray[h]-ray[-1]).upper().max(R(0))/(m*L)
        bounds.append(n*(base-(ray[h]-ref)/L)+(cost[h]**2/norm).log()
                      +1+(R(n+2)/R('3.76')).log()-m.log()/2)
        assert limit<R("-0.00157")
    if verbose:
        print(n,len(v),'reference',ref,'slope',slope,'base',base,'tail',tail)
        for h in range(8):print(h,'bound',bounds[h],'ray',ray[h])
    return max(b.upper() for b in bounds)
if __name__=='__main__':
    v=witness()
    assert cert(28050,v)<R("-0.020")
