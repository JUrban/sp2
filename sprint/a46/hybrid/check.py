"""Exact D7 hybrid rule counterexample. No nonstandard dependencies."""
from fractions import Fraction as Q
from itertools import combinations

h=Q(1,2)
e=(1,)+(0,)*6
u=(h,)*4+(Q(1,7),0,0)
v=(h,)*7
a=Q(99,100)
sites={
    'P':((0,0),(0,)*7),
    'E':((1,0),e),
    'N':((0,1),e),
    'W':((-1,0),e),
    'S':((0,-1),e),
    'U':((a,a),u),
    'V':((h,-Q(3,40)),v),
}

def diff(x,y):
    return [Q(i)-j for i,j in zip(x,y)]
def planar(x,y):
    return sum(t*t for t in diff(x,y))
def quantities(x,y):
    d=diff(x,y)
    errors=[abs(t-round(t)) for t in d]
    odd=sum(round(t) for t in d)%2
    return sum(errors),sum(t*t for t in errors)+odd*(1-2*max(errors))
def bound(c):
    if c<Q(3,2):
        return max(Q(142,125),1+Q(15,16)*(c-1))
    return min(Q(19,10),Q(11,4)-Q(5,4)*(c-1))

def check():
    selected=set()
    for i,j in combinations(sites,2):
        p,t=sites[i]
        q,s=sites[j]
        c=planar(p,q)
        S,D=quantities(t,s)
        assert c+D>=2,(i,j,c,D)
        if c<2 and S<=bound(c):
            selected.add(i+j)
        if i+j in ('PU','PV','UV'):
            print(i+j,'projected',c,'internal',D,'sum',S,'threshold',bound(c))
    print('Selected edges',sorted(selected))
    assert selected=={'PE','PN','PW','PS'}
    # U beats P at x+y>a, giving exactly the open corner up to ties.
    # Throughout its closure V beats P, checked at vertices by affinity.
    for z in [(h,h),(a-h,h),(h,a-h)]:
        assert planar(z,sites['V'][0])<planar(z,sites['P'][0])
    area=1-(1-a)**2/2
    assert area==Q(19999,20000)
    print('Hybrid area at P',area)
if __name__=='__main__':
    assert __debug__
    check()
