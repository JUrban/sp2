"""Exact checks for seven.md. Run contact_check.py for the starting bound."""
from fractions import Fraction as Q
from math import comb
from even_check import need

n=4288
a2,a4=Q(255,11264),Q(85,384)
def P(n,t):
    p=[1,t]
    for j in range(1,6):
        p.append(((2*j+n-2)*t*p[-1]-j*p[-2])/(j+n-2))
    return p

def harmonics(u):
    return Q(1,96)-u/16, (Q(3,10)-u)*Q(15,16), Q(17,24)

def large_edges():
    c0,c2,c4=harmonics(Q(1,16))
    for j in range(7):
        x=Q(j,6)
        need(P(15,x)[4]*Q(224,323)==x**4-Q(6,19)*x*x+Q(3,323))
    for j in (2,4):
        need(max(P(16,x)[j] for x in (Q(0),Q(1,2)))<=Q(1,5))
    need(0<c4/a4<c2/a2)
    B=c2*c2/a2+c4*c4/a4
    C=Q(4320,3072)*(c2/a2)**2
    need(C<=B*Q(145+8,5))
    g=n*c0-Q(15,8)-Q(3,32)*126
    need(g>0)
    for m in (2,145):
        A=B*Q(m+8,5*m)
        def f(z):return (g+4*n*z)**2-n*A*(Q(32,3072)+2*m*z)
        def df(z):return 8*n*(g+4*n*z)-2*m*n*A
        r=Q(1,4096)
        need(f(0)>0 and f(r)>0 and (df(0)>=0 or df(r)<=0))
        print('Large edge test at',m,'positive gap',min(f(0),f(r)))
    b=(Q(16,9*128)+Q(3,323))/(Q(6,19)-Q(1,9))
    need(2*b+Q(2,36)<Q(2,7))
    print('Local covariance upper',b,'trace contradiction PASS')

def cap_bound(u,co):
    # Bernstein coefficients on [lo,hi] by extrapolating from equally spaced samples.
    # Convert the polynomial p(a+(b-a)*t) from the forward-difference basis
    # to monomials, and then to Bernstein on [0,1].
    d=len(co)
    def test(a,b):
        values=[1+sum(x*y for x,y in zip(co,P(15,a+(b-a)*Q(i,d))[1:]))
                for i in range(d+1)]
        mono=[Q(0)]*(d+1)
        choose=[Q(1)]  # binomial(d*t,j)
        for j in range(d+1):
            for i,z in enumerate(choose):
                mono[i]+=z*values[0]
            values=[y-x for x,y in zip(values,values[1:])]
            choose=[(d*x-j*y)/(j+1) for x,y in zip([0]+choose,choose+[0])]
        return max(sum(mono[i]*Q(comb(k,i),comb(d,i)) for i in range(k+1))
                   for k in range(d+1))
    v=Q(1,7)
    need(u<v and v<4*u and min(co)>=0)
    top=-1
    for t in (Q(0),Q(1,4),Q(1,2)):
        a,b=(t-v)/(1-v),(t-u)/(1-u)
        for i in range(4):
            top=max(top,test(a+(b-a)*Q(i,4),a+(b-a)*Q(i+1,4)))
    need(top<0,u,top)
    m=int(1+sum(co))
    print('Projected cap',u,'max Bernstein coefficient',top,'count <=',m)
    return m

def gap(u,v,M,scale=Q(1)):
    c0,c2,c4=harmonics(u)
    g=n*c0-2*M*v*(v-u)
    V=scale*(c2*c2/a2+c4*c4/a4)*n*Q(32,3072)
    need(g>0 and g*g>V,u,v,M)
    print('Coset test',u,v,M,'gap',g*g-V)

def cosets():
    u,w,v=Q(9,112),Q(7,64),Q(1,7)
    A=cap_bound(u,[0,Q(49,2),113,0,454])
    B=cap_bound(w,[0,26,Q(443,5),Q(134,5),354])
    gap(u,v,B+(A-B)*w*(w-u)/(v*(v-u)))
    gap(Q(3,32),Q(1,6),0)
    need(max(P(16,Q(2,3))[j] for j in (2,4))<Q(1,2))
    gap(Q(3,32),Q(1,6),286,Q(3,4))

if __name__=='__main__':
    large_edges()
    cosets()
