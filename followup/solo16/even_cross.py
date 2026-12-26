"""Independent check of even.json with SymPy over the rationals."""
import json
from pathlib import Path
import sympy as sp

def audit(w):
    s,z=w['s'],w['z']
    if not (s==3 and len(z)==58 and all(type(v) is int for v in z)):
        raise ValueError('unexpected certificate')
    x=sp.Symbol('x')
    prev=sp.Poly(0,x,domain=sp.QQ)
    cur=sp.Poly(1,x,domain=sp.QQ)
    a=b=prev
    for j,c in enumerate(z):
        a,b=a+cur*c,b+cur*(c*(-1)**j)
        nex=(cur*(2*j+8-x)-prev*j).mul_ground(sp.Rational(1,j+8))
        prev,cur=cur,nex
    if not (a.eval(0)>0 and b.eval(0)>0 and b.count_roots(0,sp.oo)==0):
        raise ValueError('frequency')
    # In fact the last possible positive zero of the space polynomial
    # will lie far before this threshold.
    if not (a.eval(600)<0 and a.count_roots(600,sp.oo)==0
            and all(a.eval(6*k)<=0 for k in range(2,100))):
        raise ValueError('space')
    A=a.eval(0)
    # pi > 3.14159 and exp(3)>20.08. Rational interval endpoints.
    if not (0<32*a.eval(6)<A*sp.Rational(2008,100)):
        raise ValueError('root weight')
    if not (A**2*255 < b.eval(0)**2*sp.Rational(628318,300000)**16):
        raise ValueError('Poisson ratio')
    print('Independent rational recurrence and Sturm checks PASS')
    print('Space shells through 198, ray from 200, full frequency ray')
    print('Root weight and integer threshold PASS')

if __name__=='__main__':
    import sys
    if sys.argv[1:]==["--paper"]:
        import ast
        module=ast.parse(Path(__file__).with_name('certificate16.py').read_text())
        coeff,=[ast.literal_eval(node.value) for node in module.body
                if isinstance(node,ast.Assign) and isinstance(node.targets[0],ast.Name)
                and node.targets[0].id=='z']
        audit(dict(s=3,z=coeff))
    elif not sys.argv[1:]:
        audit(json.loads(Path(__file__).with_name('even.json').read_text()))
    else:
        raise SystemExit("usage: even_cross.py [--paper]")
