"""Audit the a46 angular estimates with integer and rational arithmetic.
Angles are enclosed via integer square roots and alternating atan series.
"""
from fractions import Fraction as Q
from functools import cache
from itertools import product, permutations
from math import isqrt

if not __debug__:
    raise RuntimeError('Assertions required')

scale = 10**20
zero, one, two = Q(0), Q(1), Q(2)
H, T, C = Q(1,2), Q(5,4), Q(36,25)
D = Q(3,5)
d = D*D
u, v, w = Q('0.633')**2, Q('0.715')**2, Q('0.75')**2
P, J, F = Q('1.02'), Q('1.28'), Q('1.6')
Amax, cap, extra = Q('1.06'), Q('0.288'), Q('0.111')
exc = Q('1.38')


@cache
def sqrt_bounds(x):
    k = isqrt(x.numerator*scale*scale//x.denominator)
    return Q(k,scale), Q(k+1,scale)


@cache
def small_atan(x):
    assert 0<=x<=H
    m, n = x.numerator, x.denominator
    a, b = m*scale, n
    total=0
    for i in range(26):
        total += ((-1)**i*a)//((2*i+1)*b)
        a *= m*m
        b *= n*n
    # The first unused positive term bounds the tail.
    return Q(total,scale), Q(total+27+a//(53*b),scale)


a, A = small_atan(Q(1,5))
b, B = small_atan(Q(1,239))
pi0, pi1 = 16*a-4*B, 16*A-4*b
beta0, beta1 = d-1/pi0, d-1/pi1
assert beta1>beta0>0


@cache
def atan(x):
    assert x>=0
    if x<=H:
        return small_atan(x)
    if x<=1:
        lo, hi=small_atan((1-x)/(1+x))
        return pi0/4-hi,pi1/4-lo
    lo, hi = atan(1/x)
    return pi0/2-hi,pi1/2-lo


@cache
def root_atan(x):
    lo, hi = sqrt_bounds(x)
    return atan(lo)[0],atan(hi)[1]


@cache
def phi(x,t=d):
    return zero if x>=4*t else root_atan((4*t-x)/x)[1]


@cache
def gap(x,y,c,upper=False):
    a=x+y-c
    if not a:
        return (pi1 if upper else pi0)/2
    z=max(zero,4*x*y-a*a)
    lo, hi=root_atan(z/(a*a))
    if a<0:
        lo,hi=pi0-hi,pi1-lo
    return hi if upper else lo


@cache
def minimum(x,y,c):
    return min(gap(r,s,c) for r,s in product(x,y))


@cache
def cost(x,r=d):
    if x>=4*r:
        return zero
    numerator=d*phi(x,r)-sqrt_bounds(x*(4*r-x))[0]/4
    return max(numerator/beta0,numerator/beta1)


def circum(x,y,c):
    return x*y*c/(4*x*y-(x+y-c)**2)


def solve(test, *box, depth=0):
    margin=test(*box)
    if margin>0:
        return [margin]
    assert depth<60,(test,box,margin)
    i=max(range(len(box)),key=lambda i:box[i][1]-box[i][0])
    x,y=box[i]
    assert y>x
    m=(x+y)/2
    return [s for piece in ((x,m),(m,y))
              for s in solve(test,*box[:i],piece,*box[i+1:],depth=depth+1)]


def report(name, margins):
    assert min(margins)>0
    print(name,len(margins),'certified integer margin floor at scale 1e12',
          (min(margins)*10**12).__floor__(),flush=True)


def group(x,y,c):
    return pi0-2*(cost(x,circum(x,y,c))+cost(y)+cost(c))


def short_box(c,delta):
    def margin(x,y):
        return gap(x[1],y[1],c)+delta-cost(x[0],circum(x[0],y[0],c))-cost(y[0])
    return margin


def empty_signature(b,c):
    def margin(x,y,z):
        return minimum(x,z,b)+minimum(y,z,c)-phi(x[0])-phi(y[0])
    return margin


def block_signature(a,b,c):
    def margin(x,y):
        gamma=minimum(x,y,c)
        if gamma>phi(x[0])+phi(y[0]):
            return gamma-phi(x[0])-phi(y[0])
        free=gamma-max(zero,Amax-minimum(x,(one,T),a))-max(zero,Amax-minimum(y,(one,T),b))
        if a==H:
            free-=Q(1,10)
        if free<=0:
            return free
        first=Q(5,18)
        step=(d-first)/64
        loss=zero
        for i in range(1,65):
            t=first+i*step
            loss+=max(zero,phi(x[0],t)+phi(y[0],t)-gamma)
        return beta0*free-step*loss
    return margin


def signatures():
    # Keep every labeling in the computation, including coincidences of the
    # fourth label with the first three. No orbit-transitivity assumption.
    squares=[one]+[two-Q(i,4) for i in range(1,8)]
    values=[squares[i.bit_count()] for i in range(128)]
    table={}
    count=0
    for q,r in product(range(128),repeat=2):
        if min(q.bit_count(),r.bit_count(),(q^r).bit_count())<4:
            continue
        count+=1
        sig=(values[q],values[r],values[q^r])
        labels={(values[s],values[q^s],values[r^s],s==0) for s in range(128)}
        assert table.setdefault(sig,labels)==labels
    types={tuple(sorted(s)) for s in table}
    assert types=={(H,one,one),(Q(3,4),Q(3,4),one),(one,one,one)}
    print('ordered negative triples after fixing 0',count,'signatures',len(table))
    return table


def charges(sig):
    assert circum(one,T,T)==Q(25,64)
    small=phi(T,H)
    large=phi(one,H)
    report('scalar charges',[
        Amax-cost(one,Q(25,64)),cap-cost(T),Q('0.05')-cost(exc),
        minimum((T,C),(T,two),H)-H,H-cap-extra,
        gap(C,C,H)-2*cap,gap(C,C,H)-Q('0.59'),
        gap(T,two,T)-Q('0.88'),root_atan((two-C)/C)[0]-H,
        2*(cap+extra)+gap(C,C,two)-phi(H)-phi(one),
        Q('0.59')+2*(cap+extra)-2*small,
        Q('0.59')+Q('0.55')+cap+extra-small-large,
        group(P,T,T),group(one,J,T),
        H-circum(T,C,F),
    ])
    report('ungrouped mixed charges',
           solve(short_box(T,zero),(one,T),(C,two))+
           solve(short_box(F,zero),(one,T),(T,C))+
           solve(short_box(C,extra),(one,T),(T,C)))
    gaps,blocks,empty=[],[],[]
    for (a,b,c),labels in sig.items():
        if a>b:
            continue
        for h in (a,b):
            gaps.extend([minimum((h,C),(one,T),h)-Q('0.55'),
                         minimum((h,C),(T,C),T-h)-cap-extra,
                         minimum((h,C),(T,C),h)-cap-extra])
        blocks.extend(solve(block_signature(a,b,c),(a,C),(b,C)))
        for g,h,i,integral in labels:
            if H<=g<=T:
                top=exc if integral and a==H else C
                empty.extend(solve(empty_signature(h,i),(a,C),(b,C),(g,top)))
    report('endpoint separations',gaps)
    report('empty-block inequalities',empty)
    report('block charges',blocks)


def critical(x,y,c):
    # All triangles in the boxes are acute. The cosine z increases in
    # both adjacent squares and decreases in the opposite one.
    low=(x[0]+y[0]-c[1])/(2*sqrt_bounds(x[0]*y[0])[1])
    high=(x[1]+y[1]-c[0])/(2*sqrt_bounds(x[1]*y[1])[0])
    t=sqrt_bounds(y[1]/(4*d))[1]
    assert 0<low<=high<sqrt_bounds(y[0]/(4*d))[0]<=t<1
    # cos(acos(z)-acos(t)) increases with z and decreases with t here.
    proj=sqrt_bounds(x[0])[0]*(low*t+sqrt_bounds((1-low**2)*(1-t**2))[0])
    return min(proj-Q('0.633'),v-(x[1]+d-2*D*proj))


def adjacent(sig):
    def margin(x):
        top=T*(1-sqrt_bounds(2*x[0])[0])+x[0]
        if top<x[1]:
            return top-x[1]
        return min(gap(top,d,a)+gap(x[1],d,b)+gap(d,d,c)-3*pi1/2 for a,b,c in sig)
    return margin


def separated(x,y):
    if y[1]<x[0]:
        return x[0]-y[1]
    return gap(x[1],d,H)+gap(y[1],d,H)-gap(x[0],y[0],T,True)


def circles(sizes,squares,companions=()):
    length=len(sizes)
    for order in permutations(range(1,length)):
        if order[0]>order[-1]:
            continue
        cycle=(0,)+order+(0,)
        total=zero
        for i,j in zip(cycle,cycle[1:]):
            assert squares[i][j]>=H
            g=gap(sizes[i],sizes[j],squares[i][j])
            if (min(i,j),max(i,j)) in companions:
                g=max(g,pi0/2)
            total+=g
        yield total-2*pi1


def multiplicity(sig):
    report('companion caps',[u-circum(P,J,J),T*(1-sqrt_bounds(2*u)[1])+u-v,
                             w-T*(1-sqrt_bounds(2*d)[0])-d])
    report('companion projection',
           solve(critical,(one,P),(T,J),(T,J))+solve(critical,(T,J),(T,J),(one,P)))
    report('one companion',solve(adjacent(sig),(d,H))+solve(separated,(d,H),(d,w)))
    orders=[]
    apex=[]
    for (a,b,c),labels in sig.items():
        for k in (2,3):
            radii=(H,w)*k+(d,)*(3-k)
            base=((one,a,b),(a,one,c),(b,c,one))
            squares=[[base[i//2][j//2] for j in range(len(radii))] for i in range(len(radii))]
            orders.extend(circles(radii,squares,[(2*i,2*i+1) for i in range(k)]))
        for g,h,i,_ in labels:
            if g!=T:
                continue
            radii=[u,v,v,H,H]
            squares=[[zero,T,T,a,b],[T,zero,one,h,i],[T,one,zero,h,i],
                     [a,h,h,zero,c],[b,i,i,c,zero]]
            if min(h,i)<H:
                assert max(h,i)>=H
                omitted=3 if h<i else 4
                del radii[omitted]
                del squares[omitted]
                for row in squares:
                    del row[omitted]
            apex.extend(circles(radii,squares))
    report('several companions',orders)
    report('apex orders',apex)


if __name__=='__main__':
    data=signatures()
    charges(data)
    multiplicity(data)
