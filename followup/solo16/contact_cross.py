"""Independent check of the contact polynomial using SymPy Sturm counts."""
import json
from pathlib import Path
import sympy as sp

def audit(w):
    if not (w["s"]==4 and w["tail"]==6 and len(w["z"])==46):
        raise ValueError("basis or scale")
    x=sp.Symbol("x")
    before=sp.Poly(0,x,domain=sp.QQ)
    current=sp.Poly(1,x,domain=sp.QQ)
    p=h=before
    for j,c in enumerate(w["z"]):
        if type(c) is not int:
            raise ValueError("coefficient")
        p,h=p+current*c,h+current*(c*(-1)**j)
        after=(current*(2*j+8-x)-before*j).mul_ground(sp.Rational(1,j+8))
        before,current=current,after
    if not (p.eval(16)>0 and p.eval(24)<0 and p.count_roots(24,sp.oo)==0):
        raise ValueError("physical signs")
    if not (h.eval(0)>0 and h.count_roots(0,sp.oo)==0):
        raise ValueError("frequency signs")
    # Use different lower estimates for exp(8) and pi.
    e0=sp.Rational(298095798,10**5)
    pi0=sp.Rational(314159265,10**8)
    if sum(8**j/sp.factorial(j) for j in range(41))<=e0:
        raise ValueError("exponential")
    if (h.eval(0)*(pi0/2)**8/16-p.eval(0))*e0<=4287*p.eval(16):
        raise ValueError("contact threshold")
    print("Both rational Sturm counts vanish and the threshold 4287 passes.")

if __name__=="__main__":
    audit(json.loads(Path(__file__).with_name("contact.json").read_text()))
