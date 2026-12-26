"""Audit high-degree radial bounds with GMP, exact rationals and no cut data."""
import argparse
import csv
from decimal import Decimal
from fractions import Fraction as Q
from hashlib import sha256
import io
import json
from math import factorial, isqrt, prod
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

if not __debug__:
    raise RuntimeError("Enable assertions")

HERE = Path(__file__).resolve().parent
SPRINT = HERE.parents[1]
A56 = SPRINT/'a56'
TABLE = HERE/'verified.csv'
FIELDS = ['dimension','degree','a06_upper','a56_upper','strict_upper','reduced_s0','reduced_upper','log2_L',
          'fourier_leaves','fourier_depth','physical_leaves','physical_depth','sha256']


def baseline():
    raw = (SPRINT/'a06/certificates.csv').read_bytes()
    assert sha256(raw).hexdigest()=='9114f3ab1078556be4b7901dc65415832114263fd487411c8228c70a4846f9dc'
    data = list(csv.DictReader(io.StringIO(raw.decode())))
    assert [int(r['dimension']) for r in data]==list(range(97,4097))
    return {int(r['dimension']): r['upper'] for r in data}


def atan(q,m):
    return sum(Q((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(m))


# By the alternating series an even number of terms is a lower bound,
# an odd number an upper bound. See the derivation in README.md.
PI_LOWER = 16*atan(5,48)-4*atan(239,15)
PI_UPPER = 16*atan(5,49)-4*atan(239,14)
assert Q(314,100)<PI_LOWER<PI_UPPER<Q(22,7)


def squared(n,s,p,h):
    """Enclose the square of the Cohn-Elkies expression by exact fractions."""
    value = Q(p,h)**2*(s/8)**n
    if n%2==0:
        value /= factorial(n//2)**2
        return value,value
    value *= Q(2**(n+1),prod(range(1,n+1,2))**2)
    return value/PI_UPPER,value/PI_LOWER


def decimal_bound(n,s,p,h,target):
    lo,hi = squared(n,s,p,h)
    exp = Decimal(target).adjusted()-35
    assert exp<0
    k = isqrt(hi.numerator*10**(-2*exp)//hi.denominator)+1
    assert 10**35<=k<10**36
    bound = str(k)[0]+'.'+str(k)[1:]+'E'+str(exp+35)
    assert Q(bound)==Q(k,10**(-exp))
    assert 0<Q(k-1,10**(-exp))**2<=lo<=hi<Q(bound)**2<Q(target)**2
    return bound


def compile_verifier(dest):
    exe = Path(dest)/'dyadic'
    subprocess.run(['g++','-std=c++17','-O3',HERE/'dyadic.cpp','-lgmpxx','-lgmp','-o',exe],check=True)
    return exe


def ray_pair(exe,n,z,s,guard=128):
    parameters = [n,len(z)-1,guard,s.numerator,s.denominator,*z]
    result = subprocess.run([exe], input=' '.join(map(str,parameters)),
                            text=True,capture_output=True)
    assert result.returncode==0,(n,result.returncode,result.stderr)
    f,fd,p,pd,lg,p0,h0 = map(int,result.stdout.split())
    assert min(f,p)>0 and 0<=min(fd,pd)<=max(fd,pd)<=140
    assert p0==sum(z)>0 and h0==sum(z[::2])-sum(z[1::2])>0
    return lg,f,fd,p,pd


def dimensions():
    return sorted(int(f.stem[1:]) for f in (A56/'certificates').glob('d*.json'))


def witness(n):
    raw = (A56/'certificates'/f'd{n}.json').read_bytes()
    data = json.loads(raw)
    assert data['dimension']==n and type(data['dimension']) is int
    return data,sha256(raw).hexdigest()


def verify(n,old,exe=None):
    data,digest = witness(n)
    z = data['laguerre']
    s = Q(data['s0'])
    assert 1<n<=4096 and 2<=len(z)<=4096 and len(z)%2==0
    assert s>0 and all(type(v) is int for v in z) and z[-1]>0
    p,h = sum(z),sum(z[::2])-sum(z[1::2])
    assert min(p,h)>0
    target = data['upper']
    assert isinstance(target,str) and 0<Q(target)<Q(old)
    bound = decimal_bound(n,s,p,h,target)
    # The physical inequality extends slightly to the left of the proposed start.
    reduced = s-Q(1,2**45)
    assert 0<reduced<s
    assert (reduced/s)**n<Q(10**14-2,10**14)**2
    sharpened = decimal_bound(n,reduced,p,h,bound)
    assert 10**14*Q(sharpened)<(10**14-2)*Q(bound)
    row = dict(dimension=n,degree=len(z)-1,a06_upper=old,a56_upper=target,
               strict_upper=bound,reduced_s0=str(reduced),reduced_upper=sharpened,
               sha256=digest)
    if exe:
        tests = ray_pair(exe,n,z,reduced)
        row.update(zip(FIELDS[7:-1],tests))
        assert digest==witness(n)[1],n
    return {k:str(v) for k,v in row.items()}


def match(dims,prior):
    with TABLE.open() as stream:
        reader = csv.DictReader(stream)
        assert reader.fieldnames==FIELDS
        rows = list(reader)
    published = [int(r['dimension']) for r in rows]
    assert published and published==list(range(280,published[-1]+1))
    dims = dims or published
    assert len(set(dims))==len(dims) and set(dims)<=set(published)
    table = [rows[n-280] for n in dims]
    for n,row in zip(dims,table):
        assert verify(n,prior[n]).items()<=row.items(),n
    print(f'Matched {len(dims)} witness identities and decimal bounds.')
    if (A56/'results.csv').exists():
        with (A56/'results.csv').open() as stream:
            other = list(csv.DictReader(stream))
        lookup = {int(r['dimension']): r for r in other}
        assert len(lookup)==len(other) and set(dims)<=lookup.keys()
        for n,r in zip(dims,table):
            o = lookup[n]
            assert all(r[k]==o[k] for k in ('dimension','degree','sha256')),n
            assert r['a06_upper']==o['previous_upper'] and r['a56_upper']==o['upper'],n
            ratio = Q(r['a06_upper'])/Q(r['a56_upper'])
            shown = Q(o['improvement'])
            unit = Q(10)**(Decimal(o['improvement']).adjusted()-9)
            assert (shown/unit).denominator==1 and 2*abs(ratio-shown)<unit,n
            assert o['improvement']==f"{Decimal(r['a06_upper'])/Decimal(r['a56_upper']):.10g}"
        print(f'Matched {len(dims)} comparison rows.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dims",type=int,nargs="*")
    parser.add_argument("--match",action="store_true",help="Recompute identities and endpoints only")
    parser.add_argument("--through",type=int,help="Use all dimensions 280 through this dimension")
    opt = parser.parse_args()
    prior = baseline()
    dims = opt.dims
    if opt.through is not None:
        assert opt.through>=280 and not dims
        dims = list(range(280,opt.through+1))
    if opt.match:
        match(dims,prior)
        return
    dims = dims or dimensions()
    with TemporaryDirectory() as temp:
        exe = compile_verifier(temp)
        out = csv.DictWriter(sys.stdout,fieldnames=FIELDS,lineterminator='\n')
        out.writeheader()
        for n in dims:
            out.writerow(verify(n,prior[n],exe))
            sys.stdout.flush()


if __name__=="__main__":
    main()
