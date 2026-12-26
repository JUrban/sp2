"""Rescale all profiles and stabilizer boxes to cover continuous ranges of n."""
from check import *
from mixed import verify

samples=[
    (30000,2,257,[13]),
    (75000,3,348,[38,4]),
    (1000000,4,826,[181,46,5]),
    (8300000,5,1670,[592,192,47,5],[1,57,18,4],[44,14,3]),
    (100000000,6,3830,[2270,850,274,65,8],[1,241,91,28,5],[187,70,22,4]),
    (500000000,7,6557,[5455,2230,840,261,62,7],[1,599,255,95,28,5],[464,198,74,22,4]),
    (2500000000,8,11214,[12817,5581,2345,857,262,61,7],[1,1444,666,281,101,29,5],[1119,516,218,78,22,4]),
    (10000000000,9,17802,[26643,12154,5530,2264,810,246,57,6],
     [1,3044,1491,689,282,98,27,5],[2359,1155,534,218,76,21,4])
]

def formula(n,p,L,w,*mix,row=None):
    row=row or read_rows()[p]
    a,b,u,F,Z,U=data([R(str(x)) for x in row])
    e0=U+(Z/2).log()/2
    airy=R(L)*T0+n*K0*sum(f*y*y for f,y in zip(F,u))/(2*L**2*Z)
    assert all(R(str(t))>=2*(p-j-1-HALF) for j,t in enumerate(w,1))
    assert (L*T0)/u[0]>2*(p-1-HALF)
    if mix:
        gainrhs=R(0)
        score=verify(n,p,0,L,w,*mix)[0]
        rad,ms=mix
        P=[[(-1/(x-y)+1/(1+x+y))/2 for y in b] for x in a]
        grad=[2*sum(P[i][j]*F[i] for i in range(p)) for j in range(p-1)]
        co=[z/grad[0] for z in grad]
        N=[HALF]+[q+HALF for q in ms]
        N[0]=HALF+sum(c*y for c,y in zip(co[1:],N[1:]))
        assert all(t>=2*(p-j-1) for j,t in enumerate(N))
        drift=sum(abs(h(x)-h(b[0])*c)*r for c,x,r in zip(co[1:],b[1:],N[1:]))
        for z,r in zip(ms,rad[1:]):
            assert z>=1 and r>z
            shape=lambda x:2*x*(1-x**2/3)**2
            rho=R(r)
            lo,hi=(z-HALF)/rho,(z+HALF)/rho
            assert 0<lo<hi<1
            single=R(2*z+1)*(1-z*(z+1)/(3*rho**2))**2
            scaled=rho*shape(lo).min(shape(hi))
            gainrhs+=(single/scaled).log()
        return (-(e0+drift/n)/R(2).log(),airy/R(n).root(3),score-n*e0-airy+gainrhs,0)
    score=check(n,0,row,L,w)[0]
    return (-e0/R(2).log(),airy/R(n).root(3),score-n*e0-airy,R(p-2)/2)


simple=[
    (5000,2,146,[6.35],[.21465,.028413,.002958]),
    (10000,2,180,[7.1],None),
    (30000,2,257,[13],None),
    (50000,3,309,[29.53,6.01],[.271411,.046037,.008892,.001787,.0002695]),
    (75000,3,353,[37.77,6.72],[.284763,.049291,.009331,.00166,.00020886]),
    (120000,3,410,[49,7],None),
    (1000000,4,826,[181,46,5],None),
    (8300000,5,1670,[592,192,47,5],None),
    (100000000,6,3830,[2270,850,274,65,8],None),
    (500000000,7,6557,[5455,2230,840,261,62,7],None),
    (2500000000,8,11214,[12817,5581,2345,857,262,61,7],None),
    (10000000000,9,17802,[26643,12154,5530,2264,810,246,57,6],None)
]

def simple_check():
    goal=((2*R.pi()).log()-1)/2
    for i,(n,p,L,w,row) in enumerate(simple):
        end=simple[i+1][0] if i+1<len(simple) else 2*10**12
        r,c,b,d=formula(n,p,L,w,row=row)
        gap=goal-r*R(2).log()
        bound=lambda k:c+(k*gap+b+d*(R(k)/n).log())/R(k).root(3)
        assert 2*gap*n>d and bound(n)<R("2.98") and bound(end)<R("2.98")
        print(n,p,end,"upper constants at endpoints",float(bound(n)),float(bound(end)))

table=[
    (".604195758726","2.761194",".957",0),
    (".604385126618","2.760130","8.923",".5"),
    (".604398862051","2.760043","15.634",1),
    (".604400309907","2.760043","23.475",0),
    (".604400505310","2.760038","27.167",0),
    (".604400536864","2.760032","32.374",0),
    (".60440054271398","2.760032","37.547",0),
    (".60440054392513","2.760032","43.080",0)
]
targets=[
    (2,44700,".601"),
    (3,76200,".602"),
    (3,168600,".603"),
    (4,1082000,".604"),
    (4,1654000,".6041"),
    (4,3014000,".6042"),
    (5,8411000,".6043"),
    (5,23270000,".60435"),
    (6,238940000,".60439"),
    (7,622500000,".604395"),
    (9,19980000000,".6044"),
    (9,865300000000,".6044005")
]
def rates_check():
    for s,t in zip(samples,table,strict=True):
        n,p=s[:2]
        r,c,b,d=formula(*s)
        l,x,y,z=map(R,t)
        assert r>l and c<x and b<y and d==z
    for p,n,r in targets:
        n0,p0=samples[p-2][:2]
        assert n>=n0 and p==p0
        l,x,y,z=map(R,table[p-2])
        slack=n*(l-R(r))*R(2).log()-x*R(n).root(3)-y-z*(R(n)/n0).log()
        print(p,n,r,"log margin",float(slack))
        assert slack>0 and x>0 and y>z>=0
if __name__=="__main__":
    simple_check()
    rates_check()
