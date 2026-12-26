"""Optional replay of the a37 Arb verifier with enlarged rounding widths."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'a37/improve'))
import data,pos
A=pos.A
P=pos.prepare([tuple(map(A,row)) for row in data.factors])
P=[(a,b,b2,c,c+A('5.01e-12','5.01e-12')) for a,b,b2,c,v in P]
assert A('1.002e-11')*A('1.999999')*5*10**10>1
slack=A('.99')-2*sum(v for a,b,b2,c,v in P)
assert slack>0 and pos.check_real(P,A('.333','.001'))[2]>A('.5')
print("Arb cross-check",pos.real(P),pos.curv(P),pos.angular(P,slack),flush=True)
