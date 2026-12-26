"""Independent audit of reciprocal corrections and the two transition prices."""
from kernel import (Q, R, a, angle, decimal, eps, pi0, pi1, root, slope,
                    triangle, U, validate)
from math import comb

S,B,C,A = a[4:]
P,mu,alpha,eta = 915,416,16270,42000
I,H,J = map(decimal,('1.855','1.878','1.98'))
K,e,k = map(decimal,('1.85','0.0011','0.309'))
factor = Q(291,50)
z0 = ((K-1)*k+e)/K

def M(q):
    return K*(1-z0*(4-B-q)/(q-B))

def goal(y):
    rho = factor*(1-y/2)
    assert 0<rho<1 and M(y)>0
    assert (7*e-1+rho*M(y))<0
    return P+mu*Q(7,16)*((7*e-1)*7/y+M(y)*(1/(2-y)+factor*(7/y-4)))

def W(n,x,y,r):
    # Upper bound via the ratio (q-c)/q.
    s = max(root(max(Q(0),1-r/x)),(2-y)/y)
    return (1/s-n)/(n+1)

def short(x,y,depth=0):
    assert depth<=25 and A<=x<y<=I
    target = goal(y)
    d = 16
    f0 = triangle(7,(S,B,C,x),d)
    if f0>=target:
        return 1,1
    w = W(7,x,y,C)
    if w<0:
        g = Q(201,200)*(f0-target)/w
        assert g>0
        boxes = [(C,U(y),18)]
        accepted = 0
        while boxes:
            c,r,m = boxes.pop()
            db = slope(6,r)*(c-C)
            ds = slope(5,U(r))*db
            if triangle(7,(S+ds,B+db,c,x),d)>=target+g*W(7,x,y,r):
                accepted += 1
            elif not m:
                break
            else:
                z = (c+r)/2
                boxes.extend(((c,z,m-1),(z,r,m-1)))
        else:
            return 1,accepted
    z = (x+y)/2
    i,j = short(x,z,depth+1)
    k,l = short(z,y,depth+1)
    return i+k,j+l

def price(i,j,l,r,x):
    assert l>=C and r<=U(H) and x>=H
    h = max(0,1-7*(i-B))
    gap = max(l-j,(2-r)**2/r)
    weight = root(gap*(x-r))
    beta = angle((x-r)/(r-i))[0]
    theta = (angle((H-l)/gap)[1]
             +angle((H-4/(4-i))*(4-j)/(2-j)**2)[1])
    gamma = (K-1)*pi1/(10*K)
    cost1 = 2*gamma-(K-1)*max(0,pi0/2-gamma-theta)
    cost2 = max(gamma,(K-1)*(2*pi1/5-beta))
    return h*mu*max(gamma/2,min(cost1,cost2))/weight

def boxes(x,y,l,r,i,j,mode,depth=0):
    assert depth<64
    r = min(r,U(y))
    j = min(j,U(r))
    l = max(l,4/(4-i))
    if j<i or r<l:
        return 0
    assert I<=x<=y<=J and B<=i<=j and C<=l<=r
    rhs = P
    s = S
    if mode=='tail':
        assert x==J
    else:
        s += slope(5,j)*(i-B)
        a,b = W(7,x,y,r),W(6,l,r,j)
        if mode=='mid':
            assert y<=H
            rhs = goal(y)+2310*a+4135*b
        else:
            assert x>=H
            m = alpha*a+eta*b
            rhs += (2-(x if m>=0 else y))*m
    lhs = triangle(7,(s,i,l,x),11)
    if lhs>=rhs and (mode in ('mid','other') or lhs>=rhs+price(i,j,l,r,x)):
        return 1
    # For b with zero hinge factor, certify the corrected conditional mean
    # directly by a further reciprocal inequality on the 5-simplex.
    if mode!="tail" and 7*(i-B)>=1 and depth>=7:
        todo = [(S,U(j),9)]
        while todo:
            lo,hi,budget = todo.pop()
            if triangle(7,(lo,i,l,x),11)>=rhs+6720*W(5,i,j,hi):
                continue
            if budget==0:
                break
            center = (lo+hi)/2
            todo.extend(((center,hi,budget-1),(lo,center,budget-1)))
        else:
            global conditioned
            conditioned += 1
            return 1
    ranges = [(x,y),(l,r),(i,j)]
    width,axis = max((b-a,idx) for idx,(a,b) in enumerate(ranges))
    assert width>0
    left,right = ranges[axis]
    center = (left+right)/2
    count = 0
    for half in ((left,center),(center,right)):
        ranges[axis] = half
        count += boxes(*ranges[0],*ranges[1],*ranges[2],mode,depth+1)
    return count

def density():
    # Direct assembly, with elementary lower rounding of each positive term.
    R7 = R[7]
    loss = comb(2000,3)*(R7-1-4/(12-decimal('2.355')**2))**5/2
    L = decimal('10.6613798993') + loss + Q(2435455380809,125000000000000)
    assert 0<loss<decimal('4.005e-10')
    Vhi = 16*pi1**3/105
    lin = root(R7**7)-L/(16*pi0**3/105)
    quad = Q(16803837047543,200000000000000)*root((4*pi0/7)**7)/Vhi**2
    assert lin>0 and quad>0
    rhs = 1-Q(P,10**6)
    d = 2*rhs/(lin+root(lin**2+4*quad*rhs))
    upper = 1+int(10**15*d)
    delta = Q(upper,10**15)
    gap = delta*(lin+delta*quad)-rhs
    assert gap>0 and delta<=decimal('0.316173758568578')
    print(f'strict upper bound 0.{upper:015d}, margin >= {int(gap*10**18)} / 10^18')

    # A second conversion using just the reference value and quadratic term.
    u = decimal("0.316373955")
    f0 = decimal("0.0002805474856")
    coef = (Q(16803837047543,200000000000000)*(root((4*pi1/7)**7)+eps)
            /(16*pi0**3/105)**2)
    d = decimal("0.316173758824605")
    lower = (d/u)*(1-f0)-d*(u-d)*coef
    assert 0<d<u and lower>rhs
    print("reference-only strict bound 0.316173758824605, margin >=",
          int((lower-rhs)*10**18), "/ 10^18")

def verify():
    global conditioned
    conditioned = 0
    validate(7,K,e,k)
    assert 0<P<10**6 and min(mu,alpha,eta)>0 and A<I<H<J<2
    assert 3<factor and (factor-3)**2<8 and factor*(1-A/2)<1
    q1 = Q(183,100)
    assert A<q1<H and 0<z0<Q(1,7)
    assert M(q1)>max(1,Q(112,9)*(q1-A)) and K*(1-z0)>max(1,7*(q1-B))
    print('short intervals and boxes',short(A,I),flush=True)
    assert triangle(7,(S,B,C,J),11)>P
    for x,y,l,r,mode in ((I,H,C,U(H),'mid'),(J,J,C,U(H),'tail'),
                         (H,J,U(H),U(J),'other'),(H,J,C,U(H),'transition')):
        print(mode,boxes(x,y,l,r,B,U(r),mode),flush=True)
    print("extra conditional checks",conditioned)
    print('7D exterior in millionths',P)
    density()

if __name__=='__main__':
    verify()
