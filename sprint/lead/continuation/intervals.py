"""Direct proofs on consecutive intervals beyond 65536. See README.md."""
from pathlib import Path
import sys
import csv

if not __debug__:
    raise RuntimeError("Enable assertions")
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/"a57/strong"))
from ranges import cases,score,values,R
from trials import extra

FIELDS=["start","stop_inclusive","trial","upper_coefficient"]
all_cases=[tuple(row)+("8.32" if i<=4 else "8.29",) for i,row in enumerate(cases)]+extra
limits=list(map(R,["2.837","2.8596","2.8991"]))


def evaluate(n,m,k):
    assert 65537<=n<=m<100000000 and 0<=k<len(all_cases)
    rows,w,nu,d,J,L0=all_cases[k]
    p=len(w)+2
    alpha=float(rows[-1])*((n+m)/2-2*p-1)
    if not J:J=int(alpha+5*alpha**.5+2)
    return score(n,m,rows,w+[0],L0=L0,shape=[7]*(p-2)+[0],discrete=(J,alpha+float(d),nu),wall=True)


def check(n,m,k,c):
    x=evaluate(n,m,k)
    assert 0<x<R(c),(n,m,k,x,c)
    v=values(n,R(c))
    assert all(x<y for x,y in zip(v,limits)),(n,m,k,c,v)
    return v


def replay(file):
    summary=[0,0,0]
    prev=65536
    with file.open() as f:
        rows=csv.reader(f)
        assert next(rows)==FIELDS
        for i,(l,r,k,c) in enumerate(rows,1):
            n,m=int(l),int(r)
            assert n==prev+1
            prev=m
            v=check(n,m,int(k),c)
            summary=[max(x,float(y.upper())) for x,y in zip(summary,v)]
            if i%500==0:print("Checked",i,m,flush=True)
    assert prev==99999999
    print("Maximum coefficients (for display)",summary)
    print("PASS",i,"intervals covering",prev-65536,"dimensions")


def ends():
    from endpoints import small,large
    last=0
    for n,c in small():
        assert n==last+1
        last=n
        assert all(x<y for x,y in zip(values(n,c),limits)),n
    assert last==65536
    print("PASS 1 through",last,flush=True)
    last=10**8
    for n,end,c,b,gap in large():
        assert n==last and end>n and 6*n*gap>=1
        for x in (n,end):
            v=values(x,c+(x*gap+b)/R(x).root(3))
            assert all(y<t for y,t in zip(v,limits)),(x,v)
        last=end
    assert last==2*10**12
    print("PASS 100000000 through",last)

if __name__=="__main__":
    replay(HERE/"coefficients.csv")
    ends()

