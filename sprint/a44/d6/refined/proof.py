"""Reproduce the refined D6 bound. Use --full for Li's two large sign tests."""
import argparse
from counts6 import (audit, baseline, endpoint, tangents, basic_angular, graphs,
                     standard_joint, counts, here)
from core import (A, X, G, P, Q, c, phi, alpha, ends, near, middle, nonnegative,
                  comb, json, witness)
from paircheck import verify_box
import signed

unit = Q(1,10**6)
margin = Q(3999,100000)
raw = json.loads((witness/'small.json').read_text())

def coefficients(idx):
    *v,r = [Q(t,10**14) for t in raw[idx]]
    return [v[i:i+16] for i in range(0,len(v),16)],r

def polys(idx,j):
    cc,r = coefficients(idx)
    F = [sum(a*b for a,b in zip(w,phi[j])) for w in cc]
    F[0] -= counts.D[j]
    return F,r

def marked_checks():
    # A little spare payment per neighbor in the singly marked case.
    cuts = [near,ends[1],ends[2],middle]
    for j in range(3):
        F,r = polys(j,j)
        a,b = cuts[j:j+2]
        boxes = counts.cellcheck([sum(F)-r-margin*unit],a,b,0,0)
        F,r = polys(j,0)
        F[0] -= Q(6,1000)*(X-2)+margin*unit
        boxes += counts.cellcheck(F,Q(2),near,-1,c(31))
        F[0] += 90*unit
        boxes += counts.cellcheck(F,Q(2),near,c(31),alpha(b,near))
        print('single mark',j,'boxes',boxes)
    # Recover the variance in a group of marks using the first price-270 row.
    cc,r = coefficients(3)
    H = sum(counts.cost(A[l],cc[l])*(1-G[l]) for l in range(1,7))/(2*unit)
    nonnegative(H-330,Q(-1),c(62))
    assert alpha(middle,middle)<c(62)
    print('shared marked variance exceeds or equals 330 per unit weight')

def pair_checks():
    N = (Q(2),near)
    # Angular prices at strongly negative cosines, plus the uniform 0.009.
    total = 0
    for l,r,p in [(Q(-1),c(-91),51),(c(-91),c(-87),c(440))]:
        total += verify_box((N,N,(l,r)),0,0,P([(p+Q(9,1000))*unit]),Q(2))
    # For 77 near directions and one mark the radial row at 78 is stronger.
    total += verify_box((N,(near,c(211)),(Q(-1),c(31))),0,0,P([2*unit]))
    assert 1150-77*2<=1000 and 2<90
    pieces = [(near,c(211),0,1150),(c(211),ends[1],0,1000),
              (ends[1],ends[2],1,1000),(ends[2],middle,2,1000)]
    for l,r,j,cost in pieces:
        F,_ = polys(6,j)
        assert len(F)==1
        total += counts.cellcheck([F[0]+cost*unit],l,r,0,0)
    print('extra pair and radial leaves',total,flush=True)

def angular_checks():
    result = {}
    for key,n,borrow,eps,floor in [('free77',77,0,180,2104),('free78',78,0,425,2219),
                                  ('first78',78,1,20,2371),('both79',79,2,1500,3355)]:
        result[key] = signed.check(here/(key+'.json'),eps*unit,floor,n,borrow)
    return result

def assemble(ang):
    rows = tangents()
    low = [v for v,r in rows[:3]]
    high = [v for v,r in rows[3:6]]
    graph = graphs()
    # The clique expression is quadratic in the size with all prices fixed.
    graph[80] = 3*(graph[79]-graph[78])+graph[77]
    usual = standard_joint()
    def raw78(n):
        v,r = rows[6]
        return v+(n-78)*r
    def pairs(n):
        return comb(n,2)*Q(9,1000)
    def marks(b):
        return min((t*high[0]+(b-t)*min(high[1:])+max(0,t-1)*330)/b for t in range(b+1))
    def angular(n):
        return pairs(n)+basic_angular(n)
    def paid(n,key):
        return pairs(n)+graph[n]+ang[key]
    cases = {
        'm>=6': marks(6),
        '3<=m<=5 n<=57': raw78(57)-5*1200,
        '3<=m<=5 n>=58': marks(3)-270+angular(58),
        'm<=2 n<=74': raw78(74)-2*1200,
        'm=2 n>=75': min((x+y)/2 for x,y in zip(low,high))-90+angular(75),
        'm<=1 n=75,76': raw78(76)-1200+angular(75),
        'm<=1 n=77': raw78(77)-1000+paid(77,'free77'),
        'm=1 n=78 first middle segment': low[0]+79*margin+paid(78,'free78'),
        'm=1 n=78 later middle segments': min(low[1:])+79*margin+paid(78,'first78'),
        'm=0 n=78': raw78(78)+paid(78,'first78'),
        'm=1 n>=79': min(low)+usual+pairs(79)+graph[79],
        'm=0 n>=80': rows[8][0]+usual*80/78+pairs(80)+graph[80],
        'm=0 n=79': rows[7][0]+paid(79,'both79')
    }
    for k,v in cases.items():
        print(k,float(v))
    key = min(cases,key=cases.get)
    print('refined minimum',key,float(cases[key]),flush=True)
    return cases[key]

def run(full):
    audit.audit(full)
    baseline()
    marked_checks()
    pair_checks()
    g = Q(4360481278,10**6)
    assert assemble(angular_checks())>g
    endpoint(g,400205359014182,400173342585461)
    print('PASS refined D6',flush=True)

if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full',action='store_true')
    run(parser.parse_args().full)
