"""Exploration only. Recheck output with replay.py."""
import sys
import json
from radial import bound
from experiment import design, candidate, loadtable
from math import exp, log


def trial(n,k,L):
    _,depth,slope,lower,_,width,start=design(n,k)
    score,data=candidate(n,k,L,depth,slope,lower,(3.7,),width,start)
    if not data:
        return float('inf'), None
    return score, data[3]


def search(n):
    best=(float('inf'),)
    for k in sorted(set(round(n*p/1000) for p in (8,10,12,14,16,18,20))):
        L0=design(n,k)[0]
        for j in range(-2,3):
            L=L0+round(n**.66/30*j)
            x,support=trial(n,k,L)
            if x<best[0]:
                best=(x,k,L,support)
    x,k,L,support=best
    val=bound(n,k,support)
    out=val.str(11,radius=False)
    score=float(val.log())
    print(n,k,L,out,score-x,score-B.get(n,score),flush=True,file=sys.stderr)
    print(json.dumps([n,k,support]),flush=True)


if __name__=="__main__":
    B=loadtable()
    for n in sys.argv[1:]:
        search(int(n))
