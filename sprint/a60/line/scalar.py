"""Cross-check scalar estimates at f802bb2 by normalized linear inequalities."""
from fractions import Fraction as Q
from itertools import product

assert __debug__
eta = Q(1,10**6)  # allowed loss in each squared demand
D0, D1, D2 = 3, Q(16,9), Q(5,9)

def W(t,d):
    return (d+4)*t*t/(d+4*t)

def P(t,d):
    z=t*(1-t)
    result=4*d*(d+2)*z/(d*(d+4)+16*z)
    assert result==2*(1-W(t,d)-W(1-t,d))
    return result

def profile(knots):
    n=len(knots)-1
    assert all(Q(i,n)**2<=v<=1 for i,v in enumerate(knots))
    def interp(t):
        k=min(n-1,int(t*n))
        return knots[k]+(knots[k+1]-knots[k])*(n*t-k)
    return n,interp

def twentieth(tail):
    return profile([Q(k,20)**2 for k in range(21-len(tail))]+[Q(v,10000) for v in tail])

def corners(n,u):
    return [Q(i,n) for i in range(1,n+1) if i<n*u]+[u]

def witness(data,u,d,triples):
    # x=1/alpha and y=beta/alpha.  Eliminate y, then pick exact witnesses.
    n,f=data
    assert max(a for a,b,c in triples)>0
    assert all(b>0 and c>0 for a,b,c in triples)
    lo,hi=Q(0),min(a/b for a,b,c in triples)
    values=[(t*t,f(t)-t*t,P(t,d)) for t in corners(n,u)]
    for (a,b,c),(r,h,p) in product(triples,values):
        # c(r-hx) <= p(a-bx)
        coef=c*h-p*b
        rhs=c*r-p*a
        if coef>0:lo=max(lo,rhs/coef)
        if coef<0:hi=min(hi,rhs/coef)
        if coef==0:assert rhs<=0
    assert lo<=hi and hi>0
    x=(lo+hi)/2
    y=max([Q(0)]+[(r-h*x)/p for r,h,p in values])
    alpha,beta=1/x,y/x
    assert 0<alpha<=1 and 0<=beta<=2
    assert all(a*alpha-c*beta>=b for a,b,c in triples)
    assert all(h>=alpha*r-beta*p for r,h,p in values)
    return hi-lo

def high(data,d,k,u):
    # f-t^2 >= (1-u)(t^2-k P(t)) up to u, and f>=t thereafter.
    n,f=data
    for i in range(n+1):
        t=Q(i,n)
        if t<=u:assert f(t)-t*t>=(1-u)*(t*t-k*P(t,d))
        if t>=u:assert f(t)>=t

def certify(name,data,d,l0,l1,triples):
    margins=[]
    for i in range(l0,l1):
        l,r=Q(i,1000),Q(i+1,1000)
        margins.append(witness(data,r,d,triples(l,r)))
    print(name,l1-l0,'slabs, minimum width of feasible 1/alpha interval',min(margins))

def single():
    data=twentieth([3035,3650,4325,5050,6050,7400,8300,8950,9500,10000])
    C=Q(7,3)
    p=lambda t:P(t,D1)
    u=lambda t:P(t,D0)/2
    for z in [Q(0),Q(1,4)]:
        assert 4*D1*(D1+2)*(21+16*z)>30*(D1*(D1+4)+16*z)
    m=Q(82,100)
    assert (D1+4*m-eta)*p(m)>(C+20*eta)*m*m
    assert (3+4*m-3*m*m-eta)*p(m)+3*m*m*u(m)>(C+20*eta)*m*m
    assert 13*Q(1,2)**2<3+2 and 10*Q(1,2)**2<D1+2
    certify('single mixed',data,D1,820,980,lambda l,r:[(D1+4*l,4-4*l,C)])
    certify('single within',data,D1,820,980,lambda l,r:[
        (3+4*l,4-4*l,C),(3+4*l-3*r*r,4-4*l-3*r*(1-r)/2,C-3*u(r))])
    s=Q(98,100)
    assert D1+4*s-3*C/5>4
    for t in [s,Q(1)]:assert 3+4*t-3*t*t-3*C/5>=4-3*s/2
    high(data,D1,Q(3,5),s)

def double():
    data=profile([Q(k,100) for k in (0,1,4,9,17,26,37,50,69,91,100)])
    C=Q(2,3)
    m=Q(895,1000)
    assert (D2+4*m-eta)*P(m,D2)>m*m*(C+20*eta)
    m=Q(4,5)
    assert (D1+4*m-eta)*min(P(m,D2),P(m,D1)/2)>m*m*(C+20*eta)
    certify('double mixed',data,D2,895,980,lambda l,r:[(D2+4*l,4-4*l,C)])
    s=Q(98,100)
    assert D2+4*s-Q(7,10)*C>4
    n,f=data
    for i in range(10):
        t=Q(i,n)
        assert f(t)-t*t>=(t*t-Q(7,10)*P(t,D2))/50
        if i<=8:assert 4*(f(t)-t*t)>=t*t-Q(8,3)*P(t,D2)
    assert f(Q(9,10))>=Q(9,10) and f(Q(1))==1
    for i in range(800,900):
        l,r=Q(i,1000),Q(i+1,1000)
        assert l-f(l)<=Q(8,3)*(1-r)*P(r,D2)/r

def aligned():
    for m,c,tail in [(797,400,[4260,5000,6050,7300,8200,8950,9500,10000]),
                     (807,380,[4260,5000,6000,7210,8200,8900,9500,10000]),
                     (813,367,[4260,4950,5950,7120,8250,8900,9500,10000]),
                     (822,350,[4260,4950,5890,7000,8250,8900,9500,10000])]:
        C=Q(c,100)
        t=Q(m,1000)
        assert (3+4*t-eta)*P(t,D0)>(C+20*eta)*t*t
        data=twentieth(tail)
        certify('aligned '+str(C),data,D0,m,950,lambda l,r:[(3+4*l,4-4*l,C)])
        high(data,D0,Q(14,5)/C,Q(19,20))

def types():
    d=Q(13,5)
    assert P(Q(1,4),d)>Q(2,5)+20*eta and 3*W(Q(1,4),d)<P(Q(1,4),d)
    g=lambda n:n*n//4
    expected={(3,1,1):{'DDO':Q(1,6)},
              (2,2,1):{'DHO':Q(16,45),'DDO':1,'DOO':Q(2,9),'ODD':Q(2,9)}}
    for sizes,rows in expected.items():
        found={}
        for seq in product('HDO',repeat=3):
            # Neither two D nor two H can have H or D as the third type.
            if (seq.count('D')>=2 or seq.count('H')>=2) and 'O' not in seq:continue
            val=-8
            for symbol,(i,j) in zip(seq,[(0,1),(0,2),(1,2)]):
                s,t=sizes[i],sizes[j]
                val+={'H':Q(2,5)*s*t+g(s+t)-g(s)-g(t),
                      'D':Q(11,9)*s*t,'O':Q(5,6)*s*t}[symbol]
            if val<0:continue
            r=''.join(seq)
            flip=r[1]+r[0]+r[2] if sizes[0]==3 else r[0]+r[2]+r[1]
            found[r if r in rows else flip]=val
        assert found==rows
    m=Q(9,10)
    for b,c in [(3,0),(0,Q(11,9)),(0,Q(5,6)),(1,Q(2,5))]:
        assert (3-c+4*m-b*m*m-eta)*P(m,D1)>m*m*(1+20*eta)
        assert Q(18,5)+3-c-eta-Q(5,4)*(1+20*eta)-D1*b/(D1+4)>4
    for t,y in [(Q(7,10),49),(Q(4,5),69),(Q(9,10),91)]:
        assert Q(y,100)-t*t>=(t*t-Q(5,4)*P(t,D1))/10
    for p,b,k in product(range(7),repeat=3):
        if 2*p+3*(b+k)>12 or b+k==4:continue
        assert Q(2,5)*p+Q(5,6)*(b+k)<3-eta
    for m in [Q(13,20),Q(1)]:
        assert Q(44,9)+m*m+Q(8,5)*(1-m)<7-eta
    print('Type and rotation cost tables passed')

single()
double()
aligned()
types()

def four(a):
    m=Q(9,10)
    for r,c in [(4,Q(36,25)),(4,Q(4,3)),(3,Q(11,9)),(3,Q(5,6)),(2,Q(2,5)),(0,0)]:
        assert (3-c+4*m-eta-(4-r)*m*m/2)*P(m,a)>(1+20*eta)*m*m
    for t,y in [(Q(7,10),49),(Q(4,5),69),(Q(9,10),91)]:
        assert Q(y,100)-t*t>=(t*t-Q(3,2)*P(t,a))/9
    print('Four-axis conversion passed',a)

four(Q(5,3))
four(Q(39,25))
