"""Independent exact checks of the count combinations and density transfer.

The local interval comparisons and exterior fractions are inputs. This file
does not import any producer or verifier from the project. Run with
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 10 venv/bin/python -B sprint/a32/local_counts.py
"""
from functools import cache
from hashlib import sha256
from itertools import combinations_with_replacement, product
from math import comb, isqrt
from pathlib import Path
import json

from flint import fmpq as Q, fmpq_mat as Matrix, fmpq_poly as Polynomial

if not __debug__:
    raise RuntimeError("Enable assertions")
root = Path(__file__).resolve().parents[2]
d5 = root / "sprint/a44/d5"
d7 = root / "sprint/a45/d7"
li = root / "external/Felpix-Studios_sphere-packing/preprints/D5-D7/data/D5/D5_BONF_R8_5_2BLK.json"
M = 10**6
X = Polynomial([0, 1])
ONE = X**0


def read(path):
    return json.loads(path.read_bytes())


def matrix(rows, scale=1):
    return Matrix([[Q(x)/scale for x in row] for row in rows])


def positive(A):
    assert A == A.transpose()
    # Coefficients of det(tI+A). A nonpositive eigenvalue would give a
    # nonnegative root.
    c = (-A).charpoly()
    assert all(c[j] > 0 for j in range(A.nrows()+1))


def square(inverse, v):
    row = Matrix([v])
    return (row*inverse*row.transpose())[0, 0]


def harmonics(dim, top):
    p = [ONE, X]
    for j in range(1, top):
        p.append(((2*j+dim-2)*X*p[j] - j*p[j-1])/(j+dim-2))
    return p[:top+1]


def coordinates(f, basis):
    out = [Q(0)]*len(basis)
    for i in reversed(range(len(basis))):
        out[i] = f[i]/basis[i][i]
        f = f - out[i]*basis[i]
    assert not f
    return out


T = [ONE, X]
for j in range(2, 15):
    T.append(2*X*T[-1] - T[-2])
L = harmonics(3, 14)
G = harmonics(7, 12)


rows = [[6769455,24853791,42010117,44874485,29660508,12312347,0,0,0,1684746],
        [8894863,22979261,22045351,9535530],
        [9169561,18526316,9356725]]


def check_graph():
    # Compute finite-interval coefficient nets by translating and elevating.
    def check(f,a,b):
        g = f(a+(b-a)*X)
        n = g.degree()
        v = [sum(g[j]*comb(i,j)/comb(n,j) for j in range(i+1)) for i in range(n+1)]
        assert min(v) >= 0 or a<b and b-a>Q(1,10**8)
        if min(v) < 0:
            z = (a+b)/2
            check(f,a,z)
            check(f,z,b)

    def testpoly(dim,row):
        assert min(row)>=0
        return sum(t*p for t,p in zip(row,harmonics(dim,len(row)-1)))/10**7

    for j,(row,r,d) in enumerate(zip(rows,[505,373,318],[9,5,3])):
        f = testpoly(5-j,row)
        z = (2*(j+1)*X-j)/(j+2)
        lo,mid,hi = z(Q(3,25)),z(Q(1,2)),Q(r,1000)
        check(-f,Q(-1),lo)
        check(1-f,lo,mid)
        check(f.derivative(),lo,hi)
        check(d-f.derivative(),lo,hi)
    for dim,r,bound,row in [
        (4,373,18,[9990000,35471412,56227373,48877187,19948839,0,0,4248919,2421305]),
        (3,318,10,[9990000,28849150,29192077,20553658,0,0,0,4391067])]:
        check(-testpoly(dim,row),Q(-1),Q(r,1000))
        assert sum(row) < bound*row[0]

    # Every closed interval used for a mark row opposite a near pair
    # either misses an angle breakpoint or has an ordinary subinterval
    # on both sides. The sole endpoint tie is a limiting contact at 1/2.
    lengths = [Q(j,1000) for j in (2010,2020,2030,2060,2140,2180,2220,2250,2280)]
    points = [Q(j,1000) for j in (-1000,-910,-870,120,220,245,255,280,380,460,490,495,497,500,505)]
    def cosine(d,e,t):
        return (d*d+e*e-t*t)/(2*d*e)
    for l,h in zip(lengths,lengths[1:]):
        lo = cosine(Q(2),Q(2),h)
        hi = cosine(lengths[0],lengths[0],l)
        assert Q(35,100)<lo<hi<=Q(1,2) and lo not in points
        assert hi not in points or hi==Q(1,2)
    assert cosine(2,lengths[0],lengths[0])>Q(495,1000)
    assert cosine(2,lengths[0],lengths[-1])>Q(340,1000)
    assert cosine(lengths[0],lengths[1],2) < Q(5075,10000)
    assert cosine(lengths[0],lengths[2],2) < Q(51,100)
    assert cosine(lengths[1],lengths[1],2) < Q(51,100)


@cache
def graph(k):
    c = [Q(row[0],10**7) for row in rows]
    h = [Q(sum(row),10**7) for row in rows]
    b1, b2 = 29*c[1]-h[1], 13*c[2]-h[2]
    assert min(b1,b2,b1*b2-42*c[2]) > 0
    K2 = k*(k*c[0]-h[0])
    K3 = b1*K2-210*k*c[1]
    K4 = b2*K3-42*c[2]*K2
    a, v = Q(2383,24000), Q(2399,1000)
    d0, d1, d2 = 2*a*(b1*b2-42*c[2]), 18*a*b2, 144*a
    assert 320*a*b2+15*d2+28*v*36 < 3000
    assert Q(17,4)*(9*d0+7*d1+8*d2)+28*v*204 < 20000
    return K4*a


def count5():
    assert sha256(li.read_bytes()).hexdigest() == "c1f95d7f3f507f2fe4ab7b57f01432007da5d012d9d41c797230fc80df35b1f2"
    data = read(li)
    assert Q(data["R_sq"]) == Q(169,100) and data["dimension"] == 5
    blocks = [matrix(a) for a in data["As"]]
    for A in blocks:
        positive(A)
    inverses = [A.inv() for A in blocks]
    z = [Q(row[-1]) for row in data["M0"][:-1]]
    loss = Q(data["M0"][-1][-1])/2
    assert loss == Q(data["claimed_U5_bound"])
    assert matrix([r[:-1] for r in data["M0"][:-1]]) == blocks[0]
    assert 2*loss >= square(inverses[0],z)
    marked = read(d5 / "marked.json")

    def radial(row):
        # Each tangent is affine in the actual two counts, regardless
        # of the reference counts used to fit it.
        *c, s, r, t = [Q(j,10**15) for j in row["v"]]
        assert len(c) == 13*(row["b"]+1) and row["radslope"] == 20000
        assert not row["mark"] or row["m"] == row["p"]-1
        c[:13] = [x-y for x,y in zip(c[:13],z)]
        q = sum(square(inverses[j],c[13*j:13*j+13]) for j in range(row["b"]+1))
        base = loss - q/2 + (s if row["mark"] else 0)
        return M*base, M*r, M*t

    def angular(name, size, layers, epsilon):
        data5 = read(d5 / (name+".json"))
        den = data5["scale"]
        assert size == data5["n"] and layers == data5["borrow"]
        F = [matrix(a,den) for a in data5["F"]]
        for j,A in enumerate(F):
            for layer in data["Bs"][:layers]:
                if j >= len(layer):
                    continue
                B = matrix(layer[j])
                R = Matrix([coordinates(f,T[:A.nrows()]) for f in L[:B.nrows()]])
                A = A + M*R.transpose()*B*R
            positive(A)
        assert len(F) == 15 and len(data5["g"]) == 16 and min(data5["g"]) >= 0
        # At (1,1,1) only the transverse degree zero matrix survives.
        diagonal = sum(F[0].entries())/6 + Q(sum(data5["g"]),2*den)
        return comb(size,2)*Q(data5["r"],den)-size*diagonal-comb(size,3)*Q(epsilon,1000)

    free = {n:angular("free"+str(n),n,0,e) for n,e in ((43,9),(44,4),(46,250))}
    free[45] = Q(comb(45,2),comb(44,2))*free[44]
    first = {n:angular("first"+str(n),n,1,e) for n,e in ((44,40),(45,22))}
    both = angular("both45",45,2,15)
    wide = angular("wide45",45,2,15)
    unmarked = {r["n"]:radial(r) for r in marked[:3]}
    reduced = radial(marked[3])
    ris = [Q(j,1000) for j in (2010,2020,2030,2060,2140,2180,2220,2250,2280)]
    keys = [(str(a),str(b),int(a>=ris[4])+int(a>=ris[7])) for a,b in zip(ris,ris[1:])]
    assert tuple(marked[3]["mark"]) == keys[0] and marked[3]["p"] == 2
    marks = {(keys.index(tuple(r["mark"])),r["p"],r["n"]):radial(r) for r in marked[4:]}
    assert len(marks) == 64
    mark_minima = []
    for p in range(5):
        cases = []
        # Count 46 stands for every larger number of near neighbors.
        # Mark count 4 stands for any m>=4, using any four choices.
        for n in range(47):
            for I in combinations_with_replacement(range(8),p):
                if p == 0:
                    u,r,_ = unmarked[min(46,max(44,n))]
                    if n == 46:
                        assert r >= 0
                    extra = first[44] if n == 44 else both if n == 45 else free[46] if n == 46 else 0
                    score = u+r*n+extra+(graph(n) if n>=44 else 0)
                else:
                    if p == 1:
                        anchor = min(45,max(43,n))
                    elif p == 2:
                        anchor = 43 if n<=43 else 44
                    elif p == 3 and n<=43:
                        anchor = 43
                    else:
                        anchor = 0
                    two = n == 43 and I == (0,0)
                    costs = []
                    for i in I:
                        u,r,t = reduced if two else marks[i,p,anchor]
                        if p == 4:
                            assert t >= 0
                        if n == 46:
                            assert r >= 0
                        costs.append(u+r*n+t*(p-1))
                    score = sum(costs)/p-120*comb(p,2)
                    if n >= 43 and p < 4:
                        score += graph(n)
                        if two:
                            score += wide - 110
                        elif p == 1 and n == 44 and I[0]<2:
                            score += wide
                        elif min(I)>=4 and n in (44,45):
                            score += first[n]
                        else:
                            score += free[n]
                cases.append((score,n,I))
        score,n,I = min(cases)
        print("D5",p,"marks, min at",n,I,"gain",float(score))
        assert score > Q(50216257 if p else 50166066,10000)
        mark_minima.append(score)
    return loss, min(mark_minima)


def signed7(data, file, index, domain, tol):
    obj = read(d7 / file)
    den = 1000*obj["scale"]
    matrices = [matrix(m,den) for m in obj["blocks"]]
    assert len(matrices) == 7 and len(obj["g"]) == 12
    a = [Q(g,den) for g in obj["g"]]
    mu = Q(obj["mu"],den)-Q(tol,M)
    ref = obj["n"]
    assert ref>2
    f = Polynomial()
    for j,C in enumerate(matrices):
        k = C.nrows()
        assert k == 7-j and C == C.transpose()
        if not j:
            positive(C)
        else:
            B = matrix(data["B"][index][j])
            V = Matrix([coordinates(p,L[:B.nrows()]) for p in T[:k]])
            positive(M*B + V.transpose()*C*V)
        # Repeated-index polynomial computed directly, avoiding the tensor.
        for i,r in product(range(k),repeat=2):
            f += C[i,r]*T[r]*((1-X**2)**j*T[i]+2*int(j==0))/3
    c = coordinates(f,G)
    assert c[0] == Q(15,16)*sum(f[i]*(Q(2,i+1)-Q(4,i+3)+Q(2,i+5))
                                for i in range(0,13,2))
    v = [int(i in (0,4,8)[:index+1]) for i in range(14)]
    share = Q(1 if index==0 else 9,10)
    gains = {}
    for n in domain:
        J = Q(n-2,ref-2)
        h = [(J-1)*y+J*w for y,w in zip(c[1:],a)]
        if n in (domain.start,domain.stop-1):
            # Rank-one criterion using the original positive definite block.
            for j in range(12):
                A = matrix(data["A"][j+1])
                assert M*share + h[j]*square(A.inv(),v) > 0
        gains[n] = (comb(n,3)*mu+comb(n,2)*(J-1)*c[0]
                    -n*(f(1)/6+sum(h)/2))
    return gains


def count7():
    assert sha256((d7 / "coeff.json").read_bytes()).hexdigest() == "f8269455327c54f80f914bdf265f6a18c3e0342df1b7020ef98971beb92e23b8"
    data = read(d7 / "coeff.json")
    assert Q(data["T"]) == 7 and min(map(Q,data["price"]))>0 and Q(data["bump"])>0
    for mat in data["A"]+data["spot"]:
        positive(matrix(mat))
    for j,mat in enumerate(read(d7 / "localized.json")):
        C = matrix(mat,10**12)
        positive(C if j == 0 else C+M*matrix(data["spot"][j]))
    anchor_floors = []
    for mats,adj in zip(data["B"],data["adjust"]):
        for B in mats:
            positive(matrix(B))
        v = list(map(Q,adj))
        anchor_floors.append(v[-1]-square(matrix(mats[0]).inv(),v[:-1]))
    C = data["spot"][0]
    v = [Q(row[-1]) for row in C]
    anchor_floors[0] += v[-1]-square(matrix([row[:-1] for row in C[:-1]]).inv(),v[:-1])
    assert all(M*x/6 > Q(w,1000) for x,w in zip(anchor_floors,(116,118,14)))
    theta = Q(data["theta"])
    def intercept(col):
        z = [Q(a)-Q(b,10**14) for a,b in zip(data["z"],col)]
        return M*(theta-square(matrix(data["A"][0]).inv(),z)/2)

    low = intercept([-25091747046,-30567195,-4858388,-168156678,-22609078268,4969216944,
        2021851367,-542968529,-4201451842,3258466263,-340852215,48508653,-5316835,-78967387])
    few = intercept([-3523990653,-22415037,33722601,-199401306,-1573026140,-1760617660,
        -598186913,1751249973,-757576686,539413770,359485772,302884064,-261430924,-135892154])
    many = intercept([-2859703648,-18038223,-26507623,-26968702,-2485142900,-856061839,
        172119087,846694152,-480317459,-13485221,151198494,-13375727,13545685,1279512])
    mins = []
    for label,score in (("low",min(low-250*k+Q(108,10**5)*comb(k,3) for k in range(132))),
                        ("high",min(Q(133*comb(n,3)-25*comb(k,3),10**5)
                         for k in range(145) for n in range(186,415) if n>=191 or k<=70))):
        print("D7",label,"gain",float(score))
        mins.append(score)
    for prefix,I,K,base,b in [
        ("nested",range(71),range(132,186),few,[1268385039,887400000,1260470050]),
        ("local",range(71,145),range(132,191),many,[527630089,803505000,1486175810])]:
        f0 = signed7(data,prefix+"0.json",0,range(max(2,I.start),145),0)
        f2 = signed7(data,prefix+"2.json",2,K,25)
        f0[0] = f0[1] = Q(0)
        b0,b1,b2 = [Q(x,10**8) for x in b]
        # At fixed middle count, the remaining two minima separate,
        # even imposing all count inequalities i <= j <= k.
        def costs(j):
            a,i = min((f0[i]-i*b0-Q(35*(comb(j,3)-comb(i,3)),10**5),i)
                      for i in I if i<=j)
            c,k = min((f2[k]-k*b2-Q(120*(comb(k,3)-comb(j,3)),10**5),k)
                      for k in K if j<=k)
            return base+a+c-j*b1,i,j,k
        score,i,j,k = min(costs(j) for j in range(I.start,K.stop))
        print("D7",prefix,"minimum at",(i,j,k),"gain",float(score))
        mins.append(score)
    thresholds = (13835806,13897841,13805042,13584460)
    assert all(value>Q(bound,10000) for value,bound in zip(mins,thresholds))
    return data, min(mins)


def certify_positive_on_ray(f):
    b = [v/comb(f.degree(),j) for j,v in enumerate(f.coeffs())]
    def subdivide(row, depth):
        if min(row)>0:
            return 1
        assert depth>0 and row[0]>0 and row[-1]>0
        a, b = [], []
        while row:
            a.append(row[0])
            b.append(row[-1])
            row = [(u+v)/2 for u,v in zip(row,row[1:])]
        return subdivide(a,depth-1)+subdivide(b[::-1],depth-1)
    return subdivide(b,60)


def sqrt_floor(x):
    scale = 10**40
    r = Q(isqrt(int(x*scale**2)),scale)
    assert r*r <= x < (r+Q(1,scale))**2
    return r


def endpoint(loss, data):
    # Machin's formula with alternating series remainders.
    def atan(k, terms):
        return sum(Q((-1)**i,(2*i+1)*k**(2*i+1)) for i in range(terms))
    lower = 16*atan(5,32)-4*atan(239,33)
    upper = 16*atan(5,33)-4*atan(239,32)
    assert 0<upper-lower<Q(1,10**40)
    v5lo,v5hi = [8*p*p/15 for p in (lower,upper)]
    for gain,alone,combined in [(Q(5000),504195709626984,504191676061307),
                                  (Q(501660,100),504194907935600,504190874376337)]:
        crop = Q(13,10)**5*v5lo-loss+gain/M
        assert crop > Q(1043997184706035,10**14)
        print("D5 density",float(gain),float(v5hi/crop),float(Q(124999,125000)*v5hi/crop))
        assert v5hi/crop < Q(alone,10**15)
        assert Q(124999,125000)*v5hi/crop < Q(combined,10**15)

    # Original D7 count cutoffs. The test polynomial is nonpositive up
    # to the cap by its factored form, so strict LP inequalities suffice.
    for r,b,roots,limit in [
        (2005,1,(-54523,-2916),144),
        (2140,0,(-77269,-39350,8536),220),
        (2355,1,(-64192,-22814,22405),414)]:
        f = (X-1+2/Q(r,1000)**2)*(1+X)**b
        for v in roots:
            f *= (X-Q(v,10**5))**2
        a = coordinates(f,G[:f.degree()+1])
        assert min(a)>0 and f(1) < (limit+1)*a[0]

    # Exact cancellation for every ordered shell triple, including orbit ties.
    for i,j,k in product(range(4),repeat=3):
        def transfer(a,b,c):
            return data["H"][f"{min(a,b)}{max(a,b)}{c}"]
        terms = [transfer(i,j,k),transfer(j,k,i),transfer(k,i,j)]
        assert sum(u for u,v in terms)==0 and len({v for u,v in terms})==1

    # Normalized Laguerre polynomials via the three-term recurrence.
    coeff = list(map(Q,data["c"]))
    lag = [ONE,ONE-Q(4,7)*X]
    for j in range(1,len(coeff)-1):
        lag.append(((4*j+7-4*X)*lag[j]-2*j*lag[j-1])/(2*j+7))
    p = sum(a*f for a,f in zip(coeff,lag))
    phat = sum((-1)**j*a*f for j,(a,f) in enumerate(zip(coeff,lag)))
    Q7 = Q(81,50)
    print("D7 Fourier positivity leaves",certify_positive_on_ray(phat),
          "negative tail leaves",certify_positive_on_ray(-p(X+7*Q7)))
    assert p(0)==Q(2435455380809,125000000000000)
    assert phat(0)==Q(16803837047543,200000000000000)
    v7lo,v7hi = [16*q**3/105 for q in (lower,upper)]
    tail = Q(comb(2000,3),2)*(Q7-1-4/(12-Q(2355,1000)**2))**5
    fourier = (4*lower/7)**3*sqrt_floor(4*lower/7)*phat(0)
    for gain,cut in [(Q(1350),316145255100659),(Q(135844,100),316145076917318)]:
        lin = v7lo*Q7**3*sqrt_floor(Q7)-Q(data["theta"])-tail-p(0)+gain/M
        number = Q(cut,10**15)/v7hi
        residual = lin*number+fourier*number**2-Q(999085,10**6)
        print("D7 density",float(gain),cut,"residual",float(residual))
        assert min(lin,fourier,residual)>0


if __name__ == "__main__":
    check_graph()
    loss, g5 = count5()
    data, g7 = count7()
    assert g5>Q(501660,100) and g7>Q(135844,100)
    endpoint(loss,data)
