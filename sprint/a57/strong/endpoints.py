"""Small dimensions and the upper tail."""
from enclose import R,ctx,goal,Path
import csv
from tiny import improve
from uniform import samples,formula
ctx.prec=220

def small():
    for n in range(1,3000):
        yield n,improve(n)
    with (Path(__file__).resolve().parents[2]/"a35"/"results.csv").open() as f:
        for i,row in enumerate(csv.DictReader(f),3000):
            n=int(row["dimension"])
            assert n==i
            v=R(row["upper"])
            assert v>0
            yield n,(v.log()+n*goal)/R(n).root(3)
        assert i==65536

def large():
    for i,rec in enumerate(samples[4:],5):
        n=rec[0]
        end=samples[i][0] if i<len(samples) else 2*10**12
        r,c,b,d=formula(*rec)
        assert d==0
        gap=goal-r*R(2).log()
        yield n,end,c,b,gap

def test(data):
    u,v=0,0
    for n,b in data:
        c=b+R(n).log()/(3*R(n).root(3))
        assert b<R("2.84") and c<R("2.9"), (n,b,c)
        u=max(u,float(b.upper()))
        v=max(v,float(c.upper()))
    print("through",n,"maxima",u,v,flush=True)

if __name__=="__main__":
    test(small())
    for n,end,c,b,gap in large():
        assert 6*n*gap>=1
        test((x,c+(x*gap+b)/R(x).root(3)) for x in [n,end])
