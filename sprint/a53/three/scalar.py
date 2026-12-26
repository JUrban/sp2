"""Run the scalar inequalities of a17 on all three profiles from pair.md."""
from fractions import Fraction as F
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'a17'/'three'))
import check_scalar as s

s.check()
s.C=F(7,3)-F(1,5)
s.VALUES=[25*k*k for k in range(11)] + [
    3035,3650,4325,5050,5890,7000,8250,8900,9500,10000,
]
s.KNOTS=[(F(k,20),F(v,10000)) for k,v in enumerate(s.VALUES)]
s.check()

s.C=F(3,2)
s.VALUES[16]=6500
s.KNOTS=[(F(k,20),F(v,10000)) for k,v in enumerate(s.VALUES)]
s.check()
