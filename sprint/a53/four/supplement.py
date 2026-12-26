"""One complementary block and the remaining phase columns. See supplement.md."""
from fractions import Fraction as F
from itertools import product
if not __debug__:
    raise RuntimeError("Enable Python assertions")

def psi(t,d):
    z=t*(1-t)
    return 4*d*(d+2)*z/(d*(d+4)+16*z)

def scalar(name,C,d,N,b,c,tail,den=20,g=1):
    # N common axes outside the replaced block, b additional shared axes.
    values=[F(k,den)**2 for k in range(den+1-len(tail))]
    values.extend(F(v,10000 if den==20 else 100) for v in tail)
    assert all(v>=F(k,den)**2 for k,v in enumerate(values))
    assert values[-2]>=F(den-1,den) and values[-1]==1
    assert 3-c>0 and F(N+b,4)<=4-c
    passed=0
    for j in range(500,950):
        l,u=F(j,1000),F(j+1,1000)
        G=4*(1-l)**2
        R=5-c-G
        if (N+b)*u*u<=R: continue
        if max(R-b*u*u/2,R/2)*psi(u,d)>C*u*u: continue
        lo,hi=0,100
        k=int(u*den)
        knots=[(F(i,den),values[i]) for i in range(k+1)]
        knots.append((u,values[k]+(u*den-k)*(values[k+1]-values[k])))
        def direct(t):
            i=int(t*den)
            v=values[i]+(t*den-i)*(values[i+1]-values[i])
            return min(v-t*t,g*t*(1-t))>=4*(1-t)**2
        if direct(l) and direct(u):
            continue
        passed+=1
        for h in (0,b) if b else (0,):
            r=R-h*u*u
            e=C-h*psi(u,d)/2
            y=G-h*g*u*(1-u)
            assert e>0,(name,j,e)
            for x,z in [(r,y)]+[(r*psi(t,d)-e*t*t,y*psi(t,d)-e*(v-t*t)) for t,v in knots]:
                if x>0: lo=max(lo,z/x)
                elif x<0: hi=min(hi,z/x)
                else: assert z<=0
        assert lo<=hi,(name,b,c,j,lo,hi)
    print(name,N,b,c,passed,"slabs")

D=F(11,9)
O=F(4,3)
X=F(36,25)
P=F(2,5)
A=F(39,25)
# a17/line14 and a17/rotation/block
for C,tail in [(4,[4260,5000,6050,7300,8200,8950,9500,10000]),
               (F(19,5),[4260,5000,6000,7210,8200,8900,9500,10000]),
               (F(367,100),[4260,4950,5950,7120,8250,8900,9500,10000]),
               (F(7,2),[4260,4950,5890,7000,8250,8900,9500,10000]),
               (4,[4260,5000,5950,7300,8200,8950,9500,10000]),
               (F(19,5),[4260,5000,5850,7210,8200,8900,9500,10000]),
               (F(7,2),[4260,4950,5850,6975,8250,8900,9500,10000])]:
    scalar("pure",C,3,9,0,0,tail)

# A single variable 3-space or 4-space without H.
for N,b,c in [(6,3,0),(6,1,P),(6,0,D),(5,4,0),(5,2,P),(5,1,D),(5,0,X)]:
    scalar("single",1,A,N,b,c,[69,91,100],10)

tail=[3035,3650,4325,5050,6050,7400,8300,8950,9500,10000]
small=[3035,3650,4325,5050,5890,7000,8250,8900,9500,10000]
# When another pure four-space has a class of three layers, we can
# use profile 0 uniformly for any one small variable block of loss >= 3.
for N,b,c in [(7,2,0),(7,0,P),(6,3,0),(6,1,P),(6,0,D)]:
    scalar("small primary",1,A,N,b,c,tail)
for b,c in [(4,0),(2,P),(1,D),(0,X)]:
    scalar("mixed 0",F(19,9),A,5,b,c,tail)
    scalar("mixed 1",F(14,9),A,5,b,c,small)
for b,c in [(3,0),(0,D)]:
    scalar("triple",F(7,3),F(16,9),6,b,c,tail,g=F(1,2))
F4=[(4,0),(1,D),(0,O)]
T=[(3,0),(0,D)]
for second,a,C,N in [(F4,F(1,3),F(2,9),1),(T,F(4,9),F(4,9),2)]:
    for (b,c),(b1,c1) in product(F4,second):
        scalar("mixed double",C,a,N,b+b1,c+c1,[26,39,54,70,90,100],10)
for j in range(3):
    scalar("TT",F(2,3),F(5,9),3,6-3*j,D*j,[17,26,37,50,69,91,100],10)
