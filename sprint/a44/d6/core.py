"""Common exact data for independent checks. No import from the audited verifier."""
from functools import cache
from hashlib import sha256
from math import comb, factorial, prod
import json
from pathlib import Path
from flint import fmpq as Q, fmpq_mat as M, fmpq_poly as P, arb, ctx

if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec = 176
root = Path(__file__).resolve().parents[3]
witness = root/'sprint/a45'
li = root/'external/Felpix-Studios_sphere-packing/preprints/D5-D7/data/D6/D6_BONF_R8_5_2BLK.json'
receipt = json.loads((root/'flags/external/6/endpoint.log').read_text().split('ENDPOINT')[0])
raw = li.read_bytes()
assert sha256(raw).hexdigest() == receipt['certificate_sha256'] == 'ea2131d8a486fb5322c920f99386dd9a5dfa2da819c32168984606687025eef1'
data = json.loads(raw)
R2 = Q(167,100)
radmax = (4*arb(R2)).sqrt().upper().fmpq()
assert radmax**2>4*R2 and radmax<Q(258457,100000)
near, middle = Q(202,100), Q(9,4)
ends = tuple(map(Q,['2','107/50','111/50','123/50','259/100']))
sizes = [4,4,4,4]
assert data['rs'] == sizes and data['dimension'] == receipt['dimension'] == 6
assert data['D'] == 14 and data['degs'] == [12,8,6]
assert tuple(map(Q,data['shells']+[data['d_end_basis']])) == ends[1:]
assert Q(data['R_sq']) == Q(receipt['radius_squared']) == R2
assert receipt['status'] == 'PASS' and receipt['D_P_T_boxes'] == [74,1493156,7423]

def read_matrix(rows):
    return M([[Q(t) for t in row] for row in rows])

Z = read_matrix(data['M0'])
A = [read_matrix(m) for m in data['As']]
B = [[read_matrix(m) for m in layer] for layer in data['Bs']]
assert len(A)==15 and list(map(len,B)) == [13,9,7]
z = M([[Z[i,16] for i in range(16)]])
loss = Z[16,16]/2
assert loss == Q(receipt['cap_loss']) == Q(data['claimed_U6_bound'])
assert all(Z[i,j]==A[0][i,j] for i in range(16) for j in range(16))
assert Z.nrows()==17 and Z==Z.transpose()
# Sylvester test via signs of coefficients of det(xI+M).
def check_pd(m,n):
    assert m==m.transpose() and m.nrows()==n
    p = m.charpoly()
    assert all((-1)**(n-i)*p[i]>0 for i in range(n+1))

def matrices():
    for m in A:
        check_pd(m,16)
    for layer in B:
        for i,m in enumerate(layer):
            check_pd(m,len(layer)-i)
    # Scalar Schur complement after proving A[0] positive definite.
    assert 2*loss >= (z*A[0].inv()*z.transpose())[0,0]
    print('Li input verified against D6 replay receipt. Matrix tests passed.')

X = P([0,1])
@cache
def harmonic(n,l):
    # Coefficients from the binomial series of (1-2xt+t^2)^(-(n-2)/2).
    f = P()
    for j in range(l//2+1):
        a = prod(Q(n-2,2)+i for i in range(l-j))
        f += a * (-1)**j * (2*X)**(l-2*j) / (factorial(j)*factorial(l-2*j))
    return f/f(1)

L = [harmonic(3,i) for i in range(15)]
G = [harmonic(6,i) for i in range(15)]
def features(k):
    u = (2*X-ends[k]-ends[k+1])/(ends[k+1]-ends[k])
    return ([P()]*sum(sizes[:k]) + [f(u) for f in L[:sizes[k]]] +
            [P()]*sum(sizes[k+1:]))

phi = [features(k) for k in range(4)]
def alpha(d,e,t=Q(2)):
    return (d*d+e*e-t*t)/(2*d*e)

def bern(f,a,b,n):
    # Transform from local powers on [0,1] and elevate the monomials.
    assert f.degree()<=n
    p = f(P([a,b-a]))
    return [sum(p[j]*comb(i,j)/comb(n,j) for j in range(i+1)) for i in range(n+1)]

def tensor(fs,a,b,n):
    return M([bern(f,a,b,n) for f in fs]).transpose()

@cache
def halves(n):
    rows = [[Q(comb(i,j),2**i) for j in range(n+1)] for i in range(n+1)]
    return (M(rows), M([r[::-1] for r in rows[::-1]]))

def nonnegative(f,a,b,depth=0):
    assert depth < 40
    if min(bern(f,a,b,f.degree())) < 0:
        m = (Q(a)+b)/2
        nonnegative(f,a,m,depth+1)
        nonnegative(f,m,b,depth+1)

def c(x):
    return Q(x,100)
def check_endpoint():
    V = arb.pi()**3/6
    base = R2**3*V-loss
    assert V/base<arb(Q(400340550250618,10**15))
    crop = base+Q(25,10**4)
    assert crop>arb(Q(12910792144812513,10**15))
    assert V/crop<arb(Q(400263029726362,10**15))
    assert V/crop*Q(12499,12500)<arb(Q(400231008683984,10**15))
    print('crop', crop)
    print('alone', V/crop)
    print('p=8e-5', V/crop*Q(12499,12500))

if __name__ == '__main__':
    matrices()
    check_endpoint()

rates = [(near,Q(2025,1000),100),(Q(2025,1000),c(203),120),
         (c(203),Q(2045,1000),140),(Q(2045,1000),middle,160)]
charges = [(c(a),c(b),P([q])) for a,b,q in [
    (-100,-91,50),(-91,-87,4),(-87,22,0),(22,25,5),(25,30,18),(30,49,45)]]
charges += [(c(49),c(50),4000*(c(50)-X)),(c(50),c(51),1000*(X-c(50)))]
