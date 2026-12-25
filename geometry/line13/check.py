"""Exact edge check for the four-gap inequality. Python standard library only."""
from itertools import product
from pathlib import Path
import json

potential=json.loads(Path(__file__).with_name('potential.json').read_text())
def energy(x):
    y=[0]
    for v in x:y.append(y[-1]+v)
    return 5*sum(t*t for t in y)-sum(y)**2

def cost(x):
    a,b,c,d=x
    return 200*sum(x)-potential[a][b][c]+potential[b][c][d]

def check():
    count=edges=0
    for v in product(range(6),repeat=4):
        count+=1
        L=cost(v)
        q=energy(v)
        if q>=100:
            assert L>=1000
            if L==1000:assert sorted(v)==[0,0,0,5]
        if L>=1000: continue
        assert q<100
        for e in product([0,1],repeat=4):
            w=tuple(x+u for x,u in zip(v,e))
            if max(w)>5 or energy(w)<=100:continue
            R=cost(w)
            assert R>1000
            # At the unique cost-1000 point the energy must be strictly below 100.
            z=[(R-1000)*a+(1000-L)*b for a,b in zip(v,w)]
            assert energy(z)<100*(R-L)**2,(v,w)
            edges+=1
    print('PASS',count,'vertices,',edges,'strict edge crossings')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    check()
