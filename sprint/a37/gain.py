"""Directed substitutions at the two certified unit-circle ratios."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"a41"))
from optimal import A, pi, endpoint
for y,c,d in [('2.17363','.31354298','2.070'), ('2.18727','.31368981','2.084')]:
    endpoint(y,c,d)
    b=pi*A(c)/(2*(pi*A(y)).cosh()**2)
    for m in [A(10**14),A(10**15),A(10**16),A(10**20)]:
        tau=m*b**2
        eta=A('5.2')*b.sqrt()+650*b+(5+tau.log()/2)/tau
        gain=(1-eta)*b/(2*A(2).log())
        print('m',m.str(3),'gain',gain.str(15))
