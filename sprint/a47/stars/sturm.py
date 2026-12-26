"""Independent Sturm checks for the close-pair polynomial certificates."""
import ast
from pathlib import Path
import sympy as sp

source = Path(__file__).resolve().parents[2] / "a48" / "low.py"
C, = [ast.literal_eval(node.value) for node in ast.parse(source.read_bytes()).body
      if isinstance(node,ast.Assign) and node.targets[0].id=="C"]
x = sp.Symbol("x")
q = sp.Rational("3.14159")
eta = sp.Rational("0.043215")
for n,N,d,B,a,b,K,U in [
    (5,40,12,19,10,3,"24.5","2.828"),
    (6,72,20,36,16,9,"49","4.61"),
    (7,126,32,61,16,20,"92","7.98")]:
    p=sp.Poly(sum(c*sp.assoc_laguerre(j,sp.Rational(n-2,2),x)
                  for j,c in enumerate(C[n])), x)
    r=sp.Poly(sum(c*(-1)**j*sp.assoc_laguerre(j,sp.Rational(n-2,2),x)
                  for j,c in enumerate(C[n])), x)
    assert r.eval(0)>0 and r.count_roots(0,sp.oo)==0
    assert p.eval(9*q/4)<0 and p.count_roots(9*q/4,sp.oo)==0
    assert p.eval(2*q)>0 and p.diff().eval(2*q)<0 and p.diff().count_roots(2*q,9*q/4)==0
    h=eta*p.eval(2*q)
    k=B+b+sp.Rational((N-B-b)*b,N-a+b)
    cap=(sp.Rational(U)*r.eval(0)-p.eval(0))/h
    assert k<sp.Rational(K)<cap
    assert (sp.Rational(U)*(1+sp.Rational(1,10**7)))**2 * (1+0 if n!=6 else 3) < (8 if n==5 else 64)
    print("Dimension",n,"degree bound",k,"valid up to",int(cap*100000)/100000,
          "polynomial roots excluded on all intervals")
    if n!=5:
        assert 17*d>4*N
        assert ((b+1)*d)**2>B*((b+1)*d+(b+1)*b*d//2)
