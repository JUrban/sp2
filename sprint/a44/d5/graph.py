"""Sharp five-dimensional clique model using integer tangents."""
import sys
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
from cliques import *

rows=[[6769455,24853791,42010117,44874485,29660508,12312347,0,0,0,1684746],
      [8894863,22979261,22045351,9535530],
      [9169561,18526316,9356725]]
s=t(120)
fs=[poly(5-j,c) for j,c in enumerate(rows)]
ys=[f(h) for f,h in zip(fs,ideal)]
c0,c1,c2=[Q(c[0],10**7) for c in rows]
h0,h1,h2=[f(1) for f in fs]
b1,b2=29*c1-h1,13*c2-h2
B=b1*b2-42*c2
a=t(2383)/24
v=t(2399)
d0,d1,d2=2*a*B,18*a*b2,144*a
W=sum(d*(g-g(s)) for d,g in zip([d0,d1,d2],ys))
def base(n):
    return n*a*(B*(n*c0-h0)-210*b2*c1)
def graph():
    assert min(B,b1,b2)>0
    projections()
    for j,f in enumerate(fs):
        p,q=ideal[j](s),ideal[j](t(500))
        r=[umax,vmax,wmax][j]
        nonnegative(-f,-1,p)
        nonnegative(1-f,p,q)
        nonnegative(f.derivative(),p,r)
        nonnegative([9,5,3][j]-f.derivative(),p,r)
    assert edge**2+ideal[1](s)>0
    assert (t(395)+t(320)*t(395)/t(800))<t(648)
    assert (2+2*t(320))*t(395)**2<t(648)
    # Derivative bound for the actual projected p_j is <=1.
    assert 5*64*a*b2+3*5*d2+28*v*36<3000
    assert Q(17,4)*(9*d0+7*d1+8*d2)+28*v*204<20000
    for n in (44,45):
        print('clique',n,float(base(n)),flush=True)
    print('costs',*[float(W(t(x))) for x in [220,245,255,280,350,460]],flush=True)
if __name__=='__main__': graph()
