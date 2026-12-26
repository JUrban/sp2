"""Optional cross-check of all production kernel and integration mesh data."""
from pathlib import Path
import sys
import check as audit

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"a05"))
import four

assert audit.grid==four.U and audit.scale==four.S
assert audit.table()==four.kernel()
n = 0
for i in range(2+int(four.U*four.R),1+int(four.U*four.J)):
    node = four.node(four.Q(i,four.U))
    assert audit.Q(str(node))==audit.sample(audit.Q(i,four.U))
    n += 1
print("exact sample matches",n)
for d in (9,10,16):
    h = 60*d*d
    cells = {(h-i,i-j,j-k,k):w for i,j,k,w in four.mesh(d)}
    assert len(cells)==len(four.mesh(d))
    assert cells==dict(audit.cells(d))
    print("mesh",d,"matches",len(cells))

# Compare the separate monomial evaluation through its smaller cutoff.
import audit as monomial
alt = monomial.samples()
assert alt==audit.table()[:len(alt)]
print("alternate rounded table matches through",monomial.J)
for d in (11,14):
    cells = {(i,j,k,l):w for i,j,k,l,w in monomial.mesh(d)}
    assert len(cells)==len(monomial.mesh(d))
    assert cells==dict(audit.cells(d))
    print("alternate mesh",d,"matches",len(cells))
