"""Direct exterior-volume comparison with the seven-dimensional polygon inequality."""
from kernel7 import integral,Q
from check import F,transfer,minimum_slope
from feedback import rat
from functools import lru_cache

b,c,a=Q(5,3),Q(12,7),Q(7,4)
q0,H,L=Q(37,21),Q(9,5),Q(229,125)
@lru_cache(None)
def ks(h):
    for i in range(1,4001):
        x=1+Q(i,4000)
        if x+(2-x)**2/(4-x-b)>=h:
            return tuple(map(rat,transfer(7,F(str(h)),F(i,1000))))
    raise AssertionError('no coefficient')

def solve(p=Q(313,10**6),mu=Q(55,10000)):
    minimum_slope(7,F('1.62'),F(str(L)))
    jb,jc=ks(L)
    long=min(integral(b,c,L),integral(b+jb*(H-a),c+jc*(H-a),H))
    assert long>=p+mu*(H-q0), ('long',float(long),float(p+mu*(H-q0)))
    def rectangle(x,y,z,t,kb,kc,depth=0):
        z=max(z,c+kc*(x-a))
        t=min(t,4-4/y)
        if z>t:
            return 1
        val=integral(b+kb*(x-a),z,x)
        target=p+mu*(y-q0+(t-c)/2)
        if val>=target:
            return 1
        assert depth<32,('short',*(float(w) for w in (x,y,z,t,val,target)))
        if 2*(y-x)>t-z:
            mid=(x+y)/2
            return rectangle(x,mid,z,t,kb,kc,depth+1)+rectangle(mid,y,z,t,kb,kc,depth+1)
        mid=(z+t)/2
        return rectangle(x,y,z,mid,kb,kc,depth+1)+rectangle(x,y,mid,t,kb,kc,depth+1)
    count=0
    for i in range(50):
        x=a+Q(i,1000)
        y=x+Q(1,1000)
        kb,kc=ks(y)
        count+=rectangle(x,y,c,4-4/y,kb,kc)
    print('7D PASS',count,'boxes','p',p,'mu',mu,flush=True)
    F0=rat('.0002805474856')
    U=rat('.316373955')
    vmin=16*rat('3.14')**3/105
    quad2=(U/vmin)**4*Q(88,49)**7*Q(16803837047543,200000000000000)**2
    assert quad2<Q(1,100)**2
    h=(p-F0)/rat('1.01')
    assert 0<h<1
    assert (1-h)*(1-F0)-h*(1-h)*rat('.01')>1-p
    return U*(1-h)
if __name__=='__main__':
    assert __debug__
    print(float(solve()))
