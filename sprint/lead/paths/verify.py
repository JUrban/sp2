"""Directed two-row representation graph check. Only flint is required."""
from pathlib import Path
from flint import fmpz
comb = fmpz.bin_uiui
from flint import arb as A, ctx
import csv
if not __debug__:
    raise RuntimeError("Enable assertions")
HERE = Path(__file__).resolve().parent


def transitions(n, k, i, j):
    den = (i-j+1)*(i+j+n-3)
    di, dj = den*(2*i+n-2), den*(2*j+n-4)
    yield (i+1, j), (i-k+1)*(i+k+n-2)*(i+n-3), di
    yield (i-1, j), (i-k)*(i+k+n-3)*(i+1), di
    yield (i, j+1), (k-j)*(j+k+n-3)*(j+n-4), dj
    yield (i, j-1), j*(k-j+1)*(j+k+n-4), dj


def dimensions(n, vertices):
    xy = {i:comb(i+n-3,i) for i in {v[0] for v in vertices}}
    z = {j:comb(j+n-5,j) for j in {v[1] for v in vertices}}
    for i, j in vertices:
        a = (2*i+n-2)*(2*j+n-4)*(i-j+1)*(i+j+n-3)*xy[i]*z[j]
        b = (n-2)*(n-4)*(i+1)*(i+n-3)
        assert a > 0 and a%b == 0
        yield a//b


def solve(rows):
    # The unnormalized transition matrix has a symmetric sparsity pattern,
    # retained during elimination even at entries whose true value is zero.
    rhs = [A(1) for row in rows]
    for i,row in enumerate(rows):
        p = row.pop(i)
        assert p>0 or p<0
        rhs[i] /= p
        for j in row:
            row[j] /= p
        for j in row:
            other = rows[j]
            a = other.pop(i)
            rhs[j] -= a*rhs[i]
            for l,y in row.items():
                other[l] = other.get(l,0)-a*y
    for i in reversed(range(len(rows))):
        for j,v in rows[i].items():
            rhs[i] -= v*rhs[j]
        assert rhs[i]>0, (i,rhs[i])
    return rhs


def bound(n,k,s,ranges,prec=224):
    ctx.prec = prec
    s = A(s)
    assert n>=6 and k>=0 and 0<s<1
    nodes = sorted((i,j) for j,a,b in ranges for i in range(a,b+1))
    loc = {v:index for index,v in enumerate(nodes)}
    assert len(nodes)>0 and len(nodes)==len(loc)
    D = list(dimensions(n,nodes))
    rows = []
    for r,(i,j) in enumerate(nodes):
        assert i>=k>=j>=0
        row = {r:-s}
        for v,a,b in transitions(n,k,i,j):
            if v in loc:
                assert a>0 and b>0
                row[loc[v]] = A(a)/b
        rows.append(row)
    weights = solve(rows)
    rank = comb(k+n-2,k) - (comb(k+n-4,k-2) if k>=2 else 0)
    cost = sum(w*d for w,d in zip(weights,D))
    assert rank>0 and cost>0
    assert s>A(1)/2 or s<=A(1)/2
    inner = 2*s-1 if s>A(1)/2 else A(0)
    return (1-s)*cost/rank*((1-s)/2)**(A(n)/2)/(1-inner**n)
