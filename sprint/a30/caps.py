"""Independent check of the spherical bounds used in a09. No upstream imports."""
from hashlib import sha256
from pathlib import Path
from math import comb
from itertools import product
from tempfile import TemporaryDirectory
import json
import subprocess
import sys
from flint import fmpq as Q, fmpq_poly as P, fmpq_mpoly_ctx, fmpq_mat, fmpz_mat, fmpz_poly

if not __debug__:
    raise RuntimeError("Enable assertions")

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SP = ROOT / 'external/alexlegeartis_SpherePackings/research'
OLD = SP / 'contact_layers_20261225'
NEST = SP / 'nested_counts_37_20261225'
DIMS = [n for n in range(9,49) if n!=24]
x = P([0,1])
mp = fmpq_mpoly_ctx.get(("u","v","t"))
u,v,t = mp.gens()


def parsehex(h):
    mantissa,exponent=h.lower().split('p')
    places=len(mantissa.partition('.')[2])
    return Q(int(mantissa.replace('.',''),16))*Q(2)**(int(exponent)-4*places)


def scalar(pair):
    a,b = pair
    return parsehex(a) + parsehex(b)


def gegenbauer(dimension,d):
    ell = Q(dimension-2,2)
    result = [P([1]),2*ell*x]
    for j in range(1,d):
        result.append((2*(ell+j)*x*result[-1]-(2*ell+j-1)*result[-2])/(j+1))
    return result[:d+1]


def pd(matrix):
    assert matrix==matrix.transpose()
    # For symmetric M, strict positivity of all coefficients of det(x I + M)
    # excludes every nonpositive eigenvalue.
    assert min((-matrix).charpoly().coeffs())>0


def positive(p,depth=0):
    """Check an integer polynomial on the unit interval."""
    assert p[0]>0 and p(1)>0 and depth<90
    shift = fmpz_poly([1,1])
    if min(fmpz_poly(p.coeffs()[::-1])(shift).coeffs())>0:
        return
    q = fmpz_poly([a<<(p.degree()-j) for j,a in enumerate(p)])
    positive(q,depth+1)
    positive(q(shift),depth+1)


def build(cert,n,cap,bound):
    """Check all PSD and the repeated-point inequalities. Return b11 + S."""
    assert cert['dim']==n and parsehex(cert['s0_hex'])==cap
    assert 0<cap<1 and type(bound) is int and bound>0
    d = cert['d_bv']
    assert len(cert['G'])==d+1
    b,c,h = [scalar(cert['b'][key]) for key in ('b00','b01','b11')]
    assert b>0 and b*h>c*c
    a = list(map(scalar,cert['a']))
    assert all(r>=0 for r in a)
    W = mp.constant(0)
    # Construct H_k using normalized Gegenbauer polynomials in n-1 dimensions.
    H = [mp.constant(1),t-u*v]
    for j in range(1,d):
        H.append(Q(1,j+n-3)*((2*j+n-3)*(t-u*v)*H[-1]-j*(1-u*u)*(1-v*v)*H[-2]))
    for k,row in enumerate(cert['G']):
        m = d+1-k
        assert row['k']==k and row['order']==m
        B = fmpq_mat([list(map(scalar,r)) for r in row['entries']])
        assert B.nrows()==B.ncols()==m
        pd(B)
        C = fmpq_mat([p.coeffs()+[Q(0)]*(m-p.length()) for p in gegenbauer(n+2*k,m-1)])
        Y = C.transpose()*B*C
        W += H[k]*mp.from_dict({(i,j,0):Y[i,j] for i,j in product(range(m),repeat=2)})
    S = Q(1,3)*(W + W.compose(u,t,v) + W.compose(v,t,u))
    assert S.compose(v,u,t)==S==S.compose(u,t,v)
    assert max(S.degrees())<=d
    value = b + sum(a) + S(1,1,1)
    assert value>0
    co = [Q(0)]*(2*d+1)
    for (i,j,k),r in S.terms():
        co[int(i+j)] += 3*r
    pair = P(co) + (2*c+h) + value/bound
    for p,r in zip(gegenbauer(n,len(a))[1:],a):
        pair += r*p/p(1)
    positive((-pair)(P([-1,cap+1])).numer())
    return S+h,d


def tensor(poly,d,cap):
    # Each row of the transform is one polar form, evaluated at i right endpoints.
    transform = []
    for i in range(d+1):
        p = (1-x)**(d-i)*(1+cap*x)**i
        transform.extend(p[j]/comb(d,j) for j in range(d+1))
    m = d+1
    mat,r = fmpq_mat(m,m,transform).numer_denom()
    power = poly.to_dict()
    A,s = fmpq_mat(m,m*m,[power.get(key,0) for key in product(range(m),repeat=3)]).numer_denom()
    for step in range(3):
        q = mat*A
        A = fmpz_mat(m,m*m,q.transpose().entries())
    assert r>0 and s>0
    return A.entries(),s*r**3


def rows(n):
    rows = next(r for r in json.loads((OLD/'results.json').read_text()) if r['dimension']==n)
    for row in rows["codes"]:
        path = (NEST if n==37 and row['file'].startswith('c') else OLD)/'caps'/row['file']
        yield path,row
    prior = json.loads((ROOT/'bounds/certificates'/f'd{n}.json').read_text())
    for row in prior.get('extra',[]):
        yield ROOT/'bounds/caps'/row['file'],row


def run(n,exe):
    checked = []
    if n==9:
        print("9D invokes de Laat et al., Table 2", flush=True)
        checked.append((Q(1003012,10**6)**2,373))
    for path,row in rows(n):
        data = path.read_bytes()
        assert sha256(data).hexdigest()==row['sha256']
        cap = Q(row['cap'])
        bound = row['count']
        S,d = build(json.loads(data),n,cap,bound)
        B,den = tensor(S,d,cap)
        maximum = max(abs(c) for c in B)
        bits = 126 + int(den).bit_length() - int(maximum).bit_length()
        if maximum*2**bits >= den*2**126:
            bits -= 1
        assert 60<=bits<=110
        raw = bytearray()
        for value in B:
            k = int((-value*2**bits)//den)
            assert k*den <= -value*2**bits < (k+1)*den
            assert -2**126 <= k < 2**126
            raw.extend(k.to_bytes(16,"little",signed=True))
        units = int(cap*2**53)
        assert Q(units,2**53)==cap
        shift = max(0,bits - (56+(n-12)//2))
        args = [exe,str(d),str(units),str(shift)]
        report = subprocess.run(args,input=raw,capture_output=True)
        assert report.returncode==0,(path,args,report.stderr)
        tau = 1/(2*(1-cap))
        assert 1<tau<2
        checked.append((tau,bound))
        print(f"PASS {path.name} v < {tau} count <= {bound} "
              f"bits={bits} shift={shift} {report.stdout.decode().strip()}",flush=True)
    values = [(str(t),v) for t,v in sorted(checked)]
    print(f"{n}D count list PASS {sha256(json.dumps(values).encode()).hexdigest()}",flush=True)


if __name__=="__main__":
    dims = list(map(int,sys.argv[1:])) or DIMS
    assert set(dims)<=set(DIMS)
    with TemporaryDirectory() as temp:
        exe = Path(temp)/'triple'
        subprocess.run(["g++","-std=c++20","-O3","-march=native","-ffp-contract=off",
                        "-fno-fast-math",HERE/"triple.cpp","-o",exe],check=True)
        for n in dims:
            run(n,exe)
