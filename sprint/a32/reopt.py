"""Reconstruct the improved D5 radial comparisons, counts and density.

Use reopt_angular.py for the polynomial inequalities on triples.
"""
from functools import cache
import json
from hashlib import sha256
from itertools import combinations_with_replacement
from math import comb
from local_counts import (Q, matrix, Matrix, square, d5, graph, check_graph,
                          L, X, Polynomial, M, read, positive)
from reopt_angular import here, t, G, B, data, witness, TRIALS


def atan(k,N):
    return sum(Q((-1)**i,(2*i+1)*k**(2*i+1)) for i in range(N))


lo_pi = 16*atan(5,32)-4*atan(239,33)
hi_pi = 16*atan(5,33)-4*atan(239,32)
assert 0 < hi_pi-lo_pi < Q(1,10**40)
Vmin,Vmax = 8*lo_pi**2/15,8*hi_pi**2/15
loss = Q(data['M0'][-1][-1])/2
A = [matrix(a) for a in data['As']]
for a in A:
    positive(a)
inv = [a.inv() for a in A]
z = [Q(row[-1]) for row in data['M0'][:-1]]
assert matrix([row[:-1] for row in data['M0'][:-1]]) == A[0]
assert 2*loss >= square(inv[0],z)
R = Q(13,10)
lengths = list(map(t,[2010,2020,2030,2060,2140,2180,2220,2250,2280]))
cutoffs = list(map(t,[2000,2140,2250,2500,2602]))
sizes = [4,3,3,3]
assert data['rs'] == sizes and list(map(Q,data['shells']+[data['d_end_basis']])) == cutoffs[1:]
keys = [(str(a),str(b),int(a>=t(2140))+int(a>=t(2250))) for a,b in zip(lengths,lengths[1:])]


@cache
def band(j):
    a,b = cutoffs[j:j+2]
    u = -1+2*(X-a)/(b-a)
    v = [Polynomial() for i in range(sum(sizes))]
    start = sum(sizes[:j])
    for i in range(sizes[j]):
        v[start+i] = L[i](u)
    h = X/2
    pi2 = Q((hi_pi**2*10**46).ceil(),10**46)
    cap = pi2*(Q(8,15)*R**5 - R**4*h + Q(2,3)*R**2*h**3-h**5/5)/2
    # Nonnegative cap on all tested radii. Use the upper pi bound.
    D = cap+sum(p*a for p,a in zip(v,z))+sum((sum(b[0].entries()) for b in B[j:]),Q(0))/6
    D += sum(sum(H[i,k] for H in A)*v[i]*v[k]/2
             for i in range(start,start+sizes[j]) for k in range(start,start+sizes[j]))
    return v,D


def bern_poly(f,a,b,n):
    g = f(a+(b-a)*X)
    assert g.degree() <= n
    return [sum(g[j]*comb(i,j)/comb(n,j) for j in range(i+1)) for i in range(n+1)]


@cache
def basis(k,a,b):
    return Matrix([bern_poly(g,a,b,k) for g in G[:k+1]])


@cache
def parts(n):
    rows = [[Q(comb(i,j),2**i) for j in range(n+1)] for i in range(n+1)]
    return Matrix(rows), Matrix([row[::-1] for row in rows[::-1]])


def certify(H,d=0):
    if min(H.entries()) >= 0:
        return 1
    assert d < 72 and min(H[0,0],H[0,H.ncols()-1],H[H.nrows()-1,0],
                         H[H.nrows()-1,H.ncols()-1]) >= 0
    pieces = parts(H.nrows()-1)
    return sum(certify((v*H).transpose(),d+1) for v in pieces)


def test(ps,a,b,l=Q(-1),u=Q(1)):
    degree = max(p.degree() for p in ps)
    F = Matrix([bern_poly(f,a,b,degree) for f in ps])
    return certify(F.transpose()*basis(len(ps)-1,l,u))


def prices(i,light):
    p = [89,112,165,120,190,160,145,120][i]
    if i < 3:
        cuts = [-1000,-820,-580,-300,-200,0,100,580]
        amounts = [80,30,55,25,5,20,p]
    else:
        cuts, amounts = [-1000,-820,50,580],[80,0,p]
    if light:
        assert i < 2
        cuts.insert(-1,495)
        amounts[0] = 60
        amounts.append([40,30][i])
    return [(t(a),t(b),q) for a,b,q in zip(cuts,cuts[1:],amounts)]


@cache
def radial_data(serialized,I,lightpair):
    o = json.loads(serialized)
    *v,s,r,tau = [Q(a,10**15) for a in o['v']]
    p = o['p'] if o['mark'] else 0
    n = o['n']
    assert len(v) == 13*(o['b']+1) and o['radslope'] == 20000
    C = [v[i:i+13] for i in range(0,len(v),13)]
    u = [x-y for x,y in zip(C[0],z)]
    cost = square(inv[0],u)+sum(square(inv[j],C[j]) for j in range(1,len(C)))
    origin = loss-cost/2
    def expressions(j):
        feature,D = band(j)
        fs = [sum(a*b for a,b in zip(c,feature)) for c in C]
        fs[0] -= D
        return fs
    boxes = 0
    if not p:
        assert I is None and len(C)==1 and (n-45)*r>=0
        i = None
    else:
        assert o['m']==p-1
        i = keys.index(tuple(o['mark']))
        x,y,k = keys[i]
        boxes += test([sum(expressions(k))-s],Q(x),Q(y))
        origin += s
    def interval(j,a,b,prices):
        fs = expressions(j)
        if b<=lengths[0]:
            fs[0] -= r+(X-2)/50
        elif b<=lengths[-1]:
            fs[0] -= tau
        if not p:
            return test(fs,a,b)
        total = 0
        # Independently use 2*s+1 bins instead of the s requested in the
        # witness. This also reduces the cosine-law overestimate.
        assert 1 <= o['split'] <= 100
        split = 2*o['split']+1
        for h in range(split):
            lo = a+(b-a)*h/split
            hi = a+(b-a)*(h+1)/split
            top = (hi**2+Q(y)**2-4)/(2*hi*Q(y))
            assert prices[0][0] == -1 and prices[-1][1] > top
            assert all(l < top for l,w,fee in prices)
            assert all(e[1]==f[0] for e,f in zip(prices,prices[1:]))
            for l,w,fee in prices:
                if l < top:
                    ps = [fs[0]+Q(p*fee,M)] + fs[1:]
                    total += test(ps,lo,hi,l,min(top,w))
        return total

    light = lightpair or (p==1 and n==44 and i in (0,1))
    boxes += interval(0,Q(2),lengths[0],prices(i,light) if p else [])
    for k in (2,3):
        boxes += interval(k,max(lengths[-1],cutoffs[k]),min(2*R,cutoffs[k+1]),
                          [(Q(-1),Q(1),0)])
    if p>1:
        if I is None:
            rows = set(range(8))
        else:
            assert len(I)==p and tuple(sorted(I))==I and i in I
            others = list(I)
            others.remove(i)
            rows = set(others)
            if p==4:
                rows.update(range(I[0]+1))
        for j in sorted(rows):
            l,h,k = keys[j]
            boxes += interval(k,Q(l),Q(h),[(Q(-1),t(300),0),(t(300),t(620),120)])
    if I is not None:
        assert p == len(I) and i in I
    return (i,p,n), (origin*M,r*M,tau*M), boxes


def radial(o,I=None,lightpair=False):
    """I=None means the full mark range. Otherwise use the known rows."""
    return radial_data(json.dumps(o,sort_keys=True),I,lightpair)


def gain(file,n,b,eps):
    # The independent upper polynomial test is at least as strong.
    k,j,e,domain = TRIALS[file]
    assert (k,j)==(n,b) and e<=eps
    assert domain == (510 if 'wide' in file.name else 505)
    _,_,base = witness(file,n,b)
    return base-comb(n,3)*eps


@cache
def standard():
    original = read(d5/'marked.json')
    old = {}
    boxes = 0
    for j,obj in enumerate(original):
        key,val,k = radial(obj,lightpair=(j==3))
        if j==3:
            assert key == (0,2,43)
            light = val
        else:
            assert key not in old
            old[key] = val
        boxes += k
    print('original radial leaves',boxes)
    free = {n:gain(d5/('free%d.json'%n),n,0,t(e)) for n,e in ((43,9),(44,4),(46,250))}
    free[45] = Q(45,43)*free[44]
    assert all(free[n] > q for n,q in zip((43,44,46),(251,357,1241)))
    return old,light,free


def minimum(files,first,wide,both,free46=1241,free44=357,free43=251,direct_pairs=False):
    old,light,original = standard()
    assert original[43]>251 and original[44]>357
    free = {43:Q(free43),44:Q(free44),45:Q(45,43)*free44,46:Q(free46)}
    new = {}
    for file in files:
        boxes = 0
        for J,o in read(file):
            I = tuple(J)
            key,expr,k = radial(o,I)
            new.setdefault((I,key),[]).append(expr)
            boxes += k
        print(file.name,sha256(file.read_bytes()).hexdigest(),'leaves',boxes)
    all_scores = []
    for p in range(5):
        cases = []
        for n in range(47):
            # n=46 also covers larger counts. p=4 covers m>=4.
            if p==0:
                row = max(44,n)
            elif p==1:
                row = max(43,min(n,45))
            elif p==2:
                row = 43 if n<=43 else 44
            elif p==3 and n<=43:
                row = 43
            else:
                row = 0
            def eval_at(expr):
                u,r,s = expr
                if n==46:
                    assert r >= 0
                if p==4:
                    assert s>=0 and r>=0
                return u+r*n+s*max(0,p-1)
            for I in combinations_with_replacement(range(8),p):
                if p:
                    def best(i):
                        key = (i,p,row)
                        return max(map(eval_at,[old[key]]+new.get((I,key),[])))
                    base = sum(map(best,I))/p-120*comb(p,2)
                    if direct_pairs:
                        base += 10*(comb(I.count(7),2)+I.count(3)*I.count(7))
                else:
                    base = eval_at(old[None,0,row])
                extra = 0
                if n<=43 and not p:
                    assert base>6400
                if n>=43 and p<=3:
                    if n==44 and I in [(0,),(1,)]:
                        extra = wide
                    elif n==45 and not p:
                        extra = both
                    elif n in (44,45) and (not p or min(I)>=4):
                        extra = first[n]
                    else:
                        extra = free[n]
                    if n==43 and I==(0,0):
                        base = max(base,eval_at(light)-120+wide-110-extra)
                    extra += graph(n)
                cases.append((base+extra,n,I))
        z,n,I = min(cases)
        print('marks',p,'cases',len(cases),'minimum',float(z),'at',n,I)
        all_scores.append(z)
    return min(all_scores)


def grid(x,places):
    a = int((10**places*x).floor())
    return f'{a//10**places}.{a%10**places:0{places}d}'


def endpoint(g, alone=None, exterior=None):
    clo = R**5*Vmin-loss+g/M
    chi = R**5*Vmax-loss+g/M
    assert 0<clo<chi
    print('gain',grid(g,10),'crop',grid(clo,25))
    assert grid(clo,25)==grid(chi,25)
    for factor,cut in [(Q(1),alone),(Q(124999,125000),exterior)]:
        lo,hi = factor*Vmin/chi,factor*Vmax/clo
        assert grid(lo,25) == grid(hi,25)
        print('factor',factor,'density',grid(lo,25),'strict upper',int((hi*10**15).ceil()),'/ 10^15')
        if cut is not None:
            assert hi < Q(cut,10**15) and Q(cut-1,10**15) < lo
    return clo


def initial():
    first = {44:gain(d5/'first44.json',44,1,t(30)),45:gain(d5/'first45.json',45,1,t(10))}
    wide = gain(d5/'wide45.json',45,2,t(7))
    both = gain(here/'both4.json',45,2,Q(32,10000))
    g = minimum([here/'restricted.json'],first,wide,both)
    assert Q(53000098002533,10**10) < g < Q(53000098002534,10**10)
    assert endpoint(Q(5300),504181221621776,504177188172003)>Q(1044027184706035,10**14)
    endpoint(g)


def larger():
    assert gain(d5/'free46.json',46,0,t(200)) > 1500
    assert gain(d5/'first44.json',44,1,t(13)) > 1971
    assert gain(here/'newwide.json',45,2,Q(65,10000)) > 2922
    first = {44:Q(1971),45:gain(here/'newfirst2.json',45,1,t(8))}
    both = gain(here/'both7.json',45,2,Q(45,10000))
    assert first[45] > 1500 and both > 4448
    g = minimum([here/'larger.json'],first,Q(2922),both,1500)
    assert Q(55024289275903,10**10) < g < Q(55024289275904,10**10)
    assert endpoint(Q(5500),504171563414197,504167530041690)>Q(1044047184706035,10**14)
    endpoint(g)
    free44 = gain(d5/'free44.json',44,0,Q(35,10000))
    assert free44 > 364
    g = minimum([here/'larger.json'],first,Q(2922),both,1500,364)
    assert Q(55084261101279,10**10) < g < Q(55084261101280,10**10)
    endpoint(g)


def latest():
    files = [here/'larger.json',here/'added.json']
    assert [len(read(f)) for f in files] == [60,43]
    first = {44:gain(here/'new44.json',44,1,t(18)),
             45:gain(here/'newfirst2.json',45,1,Q(22,10000))}
    wide = gain(here/'newwide2.json',45,2,t(7))
    both = gain(here/'both8.json',45,2,t(5))
    assert first[44] > 2050 and first[45] > 1585 and wide > 3014 and both > 4550
    g = minimum(files,{44:Q(2050),45:first[45]},wide,both,1500)
    assert Q(56024770418185,10**10) < g < Q(56024770418186,10**10)
    assert endpoint(Q(560247,100),504166615174901,504162581841980)>Q(1044057431706035,10**14)
    endpoint(g)
    free43 = gain(d5/'free43.json',43,0,Q(87,10000))
    first[45] = gain(here/'newfirst2.json',45,1,Q(17,10000))
    assert free43 > 255 and first[45] > 1592
    g = minimum(files,first,wide,both,1500,364,255)
    assert Q(56081847030343,10**10) < g < Q(56081847030344,10**10)
    endpoint(g)


def final():
    files = [here/(s+'.json') for s in ('larger','added','last')]
    assert [len(read(f)) for f in files] == [60,43,29]
    assert max(o['b'] for f in files for _,o in read(f)) <= 10
    first = {44:gain(here/'new44.json',44,1,t(18)),
             45:gain(here/'newfirst3.json',45,1,Q(24,10000))}
    free43 = gain(d5/'free43.json',43,0,Q(54,10000))
    wide = gain(here/'newwide2.json',45,2,Q(47,10000))
    both = gain(here/'both8.json',45,2,Q(195,100000))
    assert first[44]>Q(209647,100) and first[45]>Q(163798,100)
    assert free43>295 and wide>3062 and both>4598
    g = minimum(files,first,Q(3062),Q(4598),1500,357,295)
    assert Q(56503183828613,10**10) < g < Q(56503183828614,10**10)
    assert endpoint(Q(565031,100),504164305031836,504160271717396)>Q(1044062215706035,10**14)
    endpoint(g)
    first[44] = gain(here/'new44.json',44,1,Q(1775,100000))
    both = gain(here/'both8.json',45,2,Q(184,100000))
    g = minimum(files,first,wide,both,1500,357,free43)
    assert Q(56531042184990,10**10) < g < Q(56531042184991,10**10)
    endpoint(g)


if __name__ == '__main__':
    check_graph()
    initial()
    larger()
    latest()
    final()
