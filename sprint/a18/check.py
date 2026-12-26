"""Rigorous replay of weighted interpolation searches.

The search code and numerical interpolation are deliberately not imported.
"""
from pathlib import Path
import argparse
import csv
from hashlib import sha256
import json
import sys
import time

from flint import arb, arb_poly, ctx, fmpq as Q, fmpq_poly, fmpz_poly

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(ROOT / 'far'))
sys.path.insert(0,str(ROOT / 'high'))
sys.path.insert(0,str(ROOT))
from far import certify
from high import verify as high
from high import power51
base=certify.base

if not __debug__:
    raise RuntimeError('Assertions must be enabled')

def source_data(n):
    directory='high' if n<=96 else 'beyond' if n<=128 else 'far'
    root=ROOT/directory
    row=next(row for row in json.loads((root/'results.json').read_text()) if row['dimension']==n)
    data=(root/'certificates'/f'd{n}.json').read_bytes()
    assert sha256(data).hexdigest()==row['sha256']
    source=json.loads(data)
    assert source['dimension']==n
    if n==51:
        assert row['kernel_sha256']==power51.FROZEN_HASH
        return source
    if n<=96:
        if 'kernel' not in source:
            kernel=(high.RELEASE/'certificates'/f'd{n}.json').read_bytes()
            assert sha256(kernel).hexdigest()==row['kernel_sha256']
        source=high.kernel(n,source)
    return source

def previous():
    with (ROOT/'results.csv').open() as f:
        return {int(row['dimension']): row['density_strict_upper'] for row in csv.DictReader(f)}

def ray(polynomial,left,n):
    """Descartes test using two affine changes and coefficient reversal."""
    assert polynomial(left)>0 and polynomial.leading_coefficient()>0
    q=arb_poly(polynomial)(arb_poly([arb(left),arb(n)]))
    shift=arb_poly([1,2])
    stack=[(q,0)]
    accepted=0
    while stack:
        p,d=stack.pop()
        values=p.coeffs()
        assert values[0]>0 and values[-1]>0 and d<64,(values[0],values[-1],d)
        if all(a>0 for a in values):
            accepted+=1
            continue
        stack.append((p(shift),d+1))
        stack.append((arb_poly(values[::-1])(shift),d+1))
    return accepted

def check_geometry(n,source):
    if n==51:
        power51.geometry()
        return 53227
    c,x,f=[list(map(Q,source[key])) for key in ('gegenbauer','knots','phi')]
    ctx.prec=max(256,n+96)
    angular=certify.angular_polynomial(n,c)
    triangles=certify.verify_triangles(angular,x,f,base.segments)
    split=source.get('split',len(x))
    if split<len(x):
        k=Q(source['k'])
        cross=high.upstream.cross(n,c,list(map(Q,source['w'])),k)
        triangles+=high.upstream.mixed(angular,cross,x,f,split,k)
    return triangles

def evaluate(record,geometry=False):
    n=record['dimension']
    assert isinstance(n,int) and 49<=n<=279
    source=source_data(n)
    triangles=check_geometry(n,source) if geometry else None
    ctx.prec=1024
    z=list(map(Q,record['laguerre']))
    s=Q(record['s0'])
    assert len(z)>=2 and s>0
    P,H=base.polynomials(n,z)
    assert P(0)>0 and H(0)>0
    if n==51:
        density,_,_,_,pairs=power51.evaluate(record,base)
        return density,triangles,0,pairs
    C=Q(record['C'])
    t=Q(record['amplitude'])
    assert C>0 and t>0
    c,x,f=[list(map(Q,source[key])) for key in ('gegenbauer','knots','phi')]
    norm=arb(sum(c))
    assert norm>0
    rays=ray(H,Q(0),n)+ray(-P,s*(1+x[-1]),n)
    split=source.get('split',len(x))
    pairs=0
    for i,(l,r,a,b) in enumerate(base.segments(x,f)):
        u,v=(1,1) if i<split else (Q(source['w'][0]),Q(source['k'])**2)
        def cap(q):
            g=t*(-a-b*(q-1)).exp()
            return g*(2*u-v*g)/norm,-2*b*g*(u-v*g)/norm
        pairs+=base.pair(P,s,C,cap,1+l,1+r)
    power=arb(n)/2
    density=arb((P(0)+C)/H(0))*(arb(s)/8)**power/(power+1).gamma()
    return density,triangles,rays,pairs
