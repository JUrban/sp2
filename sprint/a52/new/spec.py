"""Directed parameters for the independent radial Laplace check."""
import ast
from fractions import Fraction as Q
import sys
from pathlib import Path
src=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(src/'a52/product'))
from scalar import S,I,Interval,hull,log,log2,sq,lower,upper,pi,entropy


def payload(name,key):
    # Only import rational input from the original verifier.
    tree=ast.parse((src/f'a37/improve/{name}.py').read_text())
    for node in tree.body:
        if isinstance(node,ast.Assign) and isinstance(node.targets[0],ast.Name) and node.targets[0].id==key:
            return ast.literal_eval(node.value)
    raise ValueError(key)


D=I('2.033')
assert payload('data','D')=='2.033'
c=(D-1)/2
d=I('1.999999')
g=(1+(1+sq(D)).sqrt()-D)/4
lam=c/(2*d)
lines=[tuple(map(I,row)) for row in payload('data','lines')]
classic=payload('caps','classic')
additional=payload('capvals','rows')
table=[tuple(map(I,row)) for row in classic+[x[:2] for x in additional]]
half=I('.5')
mod=lambda t: upper(hull(t,-t))
def rat(x):
    return Interval(x.numerator*S//x.denominator,-(-x.numerator*S//x.denominator))


def factors(m):
    # Correct the stationary condition exactly before taking enclosures.
    raw=[tuple(map(Q,row)) for row in payload('data','factors')]
    edges=[(1-2*a)/((Q(1,2)-a)**2+b*b) for a,b,v in raw]
    assert len(raw)==96
    new=-sum(w*r[-1] for w,r in zip(edges[1:],raw[1:]))/edges[0]
    raw[0]=(*raw[0][:2],new)
    assert sum(w*r[-1] for w,r in zip(edges,raw))==0
    assert sum(map(abs,edges))<430
    coeff=[]
    for a,b,v in raw:
        assert 0<a<3 and 0<b and a<151*b and v>0
        a,b,v=map(rat,(a,b,v))
        coeff.append((a,sq(b),hull(v,v+1/(m*d))))
    assert 2*sum(w for _,_,w in coeff)<I('.99')
    return coeff
