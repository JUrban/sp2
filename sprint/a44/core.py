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
root = Path(__file__).resolve().parents[2]
witness = root/'sprint/a31'
li = root/'external/Felpix-Studios_sphere-packing/preprints/D5-D7/data/D5/D5_BONF_R8_5_2BLK.json'
receipt = json.loads((root/'flags/external/5/endpoint.log').read_text().split('ENDPOINT')[0])
raw = li.read_bytes()
assert sha256(raw).hexdigest() == receipt['certificate_sha256'] == 'c1f95d7f3f507f2fe4ab7b57f01432007da5d012d9d41c797230fc80df35b1f2'
data = json.loads(raw)
radius = Q(13,10)
near, middle = Q(201,100), Q(57,25)
ends = tuple(map(Q,['2','107/50','9/4','5/2','1301/500']))
sizes = [4,3,3,3]
assert data['rs'] == sizes and data['dimension'] == receipt['dimension'] == 5
assert data['D'] == 16 and data['degs'] == [14,6,6]
assert tuple(map(Q,data['shells']+[data['d_end_basis']])) == ends[1:]
assert Q(data['R_sq']) == Q(receipt['radius_squared']) == radius**2
assert receipt['status'] == 'PASS' and receipt['D_P_T_boxes'] == [16,174998,12042]

def read_matrix(rows):
    return M([[Q(t) for t in row] for row in rows])

Z = read_matrix(data['M0'])
A = [read_matrix(m) for m in data['As']]
B = [[read_matrix(m) for m in layer] for layer in data['Bs']]
assert len(A)==17 and list(map(len,B)) == [15,7,7]
z = M([[Z[i,13] for i in range(13)]])
loss = Z[13,13]/2
assert loss == Q(receipt['cap_loss']) == Q(data['claimed_U5_bound'])
assert all(Z[i,j]==A[0][i,j] for i in range(13) for j in range(13))
assert Z.nrows()==14 and Z==Z.transpose()
# Sylvester test via signs of coefficients of det(xI+M).
def check_pd(m,n):
    assert m==m.transpose() and m.nrows()==n
    p = m.charpoly()
    assert all((-1)**(n-i)*p[i]>0 for i in range(n+1))

def matrices():
    for m in A:
        check_pd(m,13)
    for layer in B:
        for i,m in enumerate(layer):
            check_pd(m,len(layer)-i)
    # Scalar Schur complement after proving A[0] positive definite.
    assert 2*loss >= (z*A[0].inv()*z.transpose())[0,0]
    print('Li input verified against D5 replay receipt. Matrix tests passed.')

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
G = [harmonic(5,i) for i in range(17)]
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

def check_endpoint():
    v = 8*arb.pi()**2/15
    crop = radius**5*v-loss+Q(870,10**6)
    assert v/(radius**5*v-loss)<arb(Q(504437299023206166,10**18))
    assert crop>arb(Q(1043584184706035,10**14))
    assert v/crop<arb(Q(504395245832234,10**15))
    assert v/crop*Q(124999,125000)<arb(Q(504391210670268,10**15))
    print('crop', crop)
    print('alone', v/crop)
    print('p=8e-6', v/crop*Q(124999,125000))

if __name__ == '__main__':
    matrices()
    check_endpoint()
