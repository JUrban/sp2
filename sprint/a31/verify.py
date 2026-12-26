"""Replay all new checks, assuming Li's master certificate inequalities."""
if not __debug__:raise SystemExit("Enable assertions for the replay.")
from common import *
import pairs,graph,tangent,rowcheck

assert data['rs']==[4,3,3,3] and data['degs']==[14,6,6]
assert breaks==[Q(2),Q(107,50),Q(9,4),Q(5,2),Q(1301,500)]
assert Q(data['R_sq'])==R**2
assert all(M[i,j]==As[0][i,j] for i in range(13) for j in range(13))
assert len(As)==17
for m in [M,*As,*(m for b in Bs for m in b)]:
    assert m==m.transpose()
    for i in range(1,m.nrows()+1):
        assert (m is M and i==14 and M.det()==0) or Mat([[m[y,x] for x in range(i)] for y in range(i)]).det()>0
tangent.check()
rowcheck.check()
graph.check()
pairs.all_pairs()
V=8*arb.pi()**2/15
C=R**5*V-M[13,13]/2+Q(870,10**6)
print("new cropped volume",C)
print("density from crop alone",V/C)
print("with a19, p=8e-6",V*(1-Q(8,10**6))/C)
assert V/C<Q(504395245832234,10**15)
assert V*(1-Q(8,10**6))/C<Q(504391210670268,10**15)
