"""Upper bounds for a three-cap volume with fixed three angles and heights."""
from core import *
from functools import lru_cache
from itertools import combinations
from paircheck import vol
from flint import arb_mat as AM

edges = tuple(combinations(range(3),2))

# Upper envelope for the D6 radial ratio, including derivative sign tests.
env = X**3*(1+9*(1-X)/11+18*(1-X)**2/143-2*(1-X)**3/143+9*(1-X)**4/2431)
def derivatives():
    p = env
    for n in range(8):
        nonnegative(p,Q(0),Q(1))
        p = X**3*((2-X)*p.derivative()+2*n*p)

def F(c):
    z = 2/(1+(arb(1)+c).sqrt())
    b = 1-z
    return z**3*(1+9*b/11+18*b**2/143-2*b**3/143+9*b**4/2431)

def Fprime(c):
    z = 2/(1+(arb(1)+c).sqrt())
    b = 1-z
    d = 3*z**2*(1+9*b/11+18*b**2/143-2*b**3/143+9*b**4/2431)
    d -= z**3*(Q(9,11)+36*b/143-6*b**2/143+36*b**3/2431)
    return -d*z**3/(4*(2-z))

@cache
def hermite_matrix(nodes):
    n = 2*len(nodes)+1
    v = [Q(0)]+list(nodes)
    rows = [[x**i for i in range(n)] for x in v]
    rows.extend([[0]+[i*x**(i-1) for i in range(1,n)] for x in nodes])
    return AM(M(rows).inv())

def hermite(Qm,low,high,delta,nodes):
    # Uniform simplex moments of z=(q-low)/(high-low).
    width = high-low
    assert width>0
    f = {}
    for i in range(3):
        for j in range(i,3):
            key = tuple(int(k==i)+int(k==j) for k in range(3))
            f[key] = arb((Qm[i,j]-low)*(1 if i==j else 2)/width)
    power = {(0,0,0):arb(1)}
    moments = [arb(1)]
    for k in range(1,2*len(nodes)+1):
        p = {}
        for (x,y,z),u in power.items():
            for (a,b,c),v in f.items():
                idx = (x+a,y+b,z+c)
                p[idx] = p.get(idx,0)+u*v
        power = p
        moments.append(sum(u*factorial(x)*factorial(y)*factorial(z)
                           for (x,y,z),u in p.items())*2/factorial(2*k+2))
    t = [delta*(low+width*n) for n in nodes]
    b = [F(delta*low)] + [F(u) for u in t] + [Fprime(u)*delta*width for u in t]
    return (AM([moments])*hermite_matrix(nodes)*AM([b]).transpose())[0,0]

@lru_cache(maxsize=16384)
def angle_data(u,v,w):
    G = M([[1,u,v],[u,1,w],[v,w,1]])
    assert G.det()>0 and max(abs(u),abs(v),abs(w))<1
    return G.inv(),4*arb.pi()/(945*arb(G.det()).sqrt())

@lru_cache(maxsize=32768)
def simple_bound(ang,d):
    inv,z = angle_data(*ang)
    h = M([[v/2 for v in d]])
    lm = h*inv
    if min(lm.entries())<=0:
        q = min(vol(d[i],d[j],a).upper().fmpq() for (i,j),a in zip(edges,ang))
        return arb(q),arb(0),None
    p2 = (lm*h.transpose())[0,0]
    delta = R2-p2
    if delta<=0:
        return arb(0),arb(0),None
    Qm = M([[inv[i,j]/(lm[0,i]*lm[0,j]) for j in range(3)] for i in range(3)])
    low = 1/p2
    high = max(Qm[i,i] for i in range(3))
    mean = (sum(Qm.entries())+sum(Qm[i,i] for i in range(3)))/12
    assert low<=mean<=high and low<high
    ratio = (mean-low)/(high-low)
    pre = z*delta**4*arb(delta).sqrt()/prod(lm.entries())
    chord = pre*((1-ratio)*F(delta*low)+ratio*F(delta*high))
    return chord,pre*F(delta*mean),(Qm,low,high,delta,pre)

@lru_cache(maxsize=8192)
def hermite_bound(ang,d,order):
    Qm,low,high,delta,pre = simple_bound(ang,d)[2]
    nodes = (Q(1,4),Q(3,4)) if order==4 else (Q(1,6),Q(1,2),Q(5,6))
    return pre*hermite(Qm,low,high,delta,nodes)

def acceptable(ang,d,goal):
    # Jensen only prevents trying a more expensive test. It never accepts.
    easy,jensen,qdata = simple_bound(ang,d)
    if easy <= goal: return True
    if qdata is None or jensen>goal: return False
    if hermite_bound(ang,d,4)<=goal: return True
    return hermite_bound(ang,d,6)<=goal

if __name__=='__main__':
    derivatives()
    ang = (Q(1,2),)*3
    d = (Q(2),)*3
    print(simple_bound(ang,d))
    print(hermite_bound(ang,d,4))
    print(hermite_bound(ang,d,6))
