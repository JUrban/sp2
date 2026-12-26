"""Audit the sharper continuation table using subdivided graph trials.

This reuses a57's analytic bound score. The table check, parameters,
subdivision, target comparison, and both endpoint routes are separate.
"""
import ast
import csv
import sys
import re
from collections import Counter
from decimal import Decimal as D, getcontext
from pathlib import Path
if not __debug__:
    raise RuntimeError("Enable assertions")

here=Path(__file__).resolve().parent
sprint=here.parents[1]
src=sprint/"lead/continuation"
sys.path.insert(0,str(here.parent/"graph"))
from intervals import asbox as R, log, cube_root
from ends import small,large,A,targets,ctx
from enclose import score
ctx.prec=260
getcontext().prec=90
goals=["2.837","2.8596","2.8991"]
targets[:]=list(map(A,goals))


def decimal_parameters(path,name):
    text=path.read_text()
    def read(z):
        if isinstance(z,(ast.List,ast.Tuple)):
            return [read(x) for x in z.elts]
        if isinstance(z,ast.Subscript):
            assert ast.get_source_segment(text,z)=="read_rows()[5]"
            line,=[v for v in (sprint/"a57/rows.txt").read_text().splitlines() if v.startswith("5 ")]
            return list(map(D,line.split()[1:]))
        return D(ast.get_source_segment(text,z))
    seq,=[r.value for r in ast.parse(text).body if isinstance(r,ast.Assign) and r.targets[0].id==name]
    return read(seq)


def parameters():
    raw=decimal_parameters(sprint/"a57/strong/ranges.py","cases")
    assert len(raw)==10
    for i,rec in enumerate(raw):rec.append(D("8.32") if i<5 else D("8.29"))
    raw+=decimal_parameters(src/"trials.py","extra")
    assert len(raw)==13
    return raw


def table():
    # Fixed-point integer interval comparisons, independent of Arb.
    lo=65537
    worst=[(0,None)]*3
    with (src/"coefficients.csv").open() as f:
        rows=csv.reader(f)
        assert next(rows)==["start","stop_inclusive","trial","upper_coefficient"]
        for x,y,z,c in rows:
            a,b,k=map(int,(x,y,z))
            assert lo==a<=b<10**8 and 0<=k<13 and re.fullmatch(r'2\.\d{10}',c)
            lo=b+1
            r=log(a)/cube_root(a)
            for i,(target,extra) in enumerate(zip(goals,[R(0),r/8,r/3],strict=True)):
                val=R(c)+extra
                assert val<R(target),(a,b,k,i,val)
                if val.hi>worst[i][0]:worst[i]=(val.hi,(a,b,k,c,val,R(target)-val))
            yield a,b,k,c
    assert lo==10**8
    for i,(_,entry) in enumerate(worst):
        print(goals[i],"worst block and slack",entry,flush=True)


def checks():
    rows=list(table())
    assert len(rows)==2356 and sum(b-a+1 for a,b,*_ in rows)==99934463
    print("counts",sorted(Counter(k for _,_,k,_ in rows).items()),flush=True)
    params=parameters()
    count=0
    least=None
    for i,(a,b,k,c) in enumerate(rows,1):
        labels,widths,power,delta,limit,L=params[k]
        p=len(widths)+2
        assert p in [3,4,5] and len(labels)==2*p-1
        assert all(x>y>0 for x,y in zip(labels,labels[1:]))
        m=D(a+b)/2-2*p-1
        alpha=m*labels[-1]
        J=int(limit)
        assert J==limit and J>=0
        if J==0:
            J=int(alpha+5*alpha.sqrt()+2)
        assert J>=1 and J<a-2*p-1 and alpha+delta>0
        # Freeze the original center and support. Compute a separate
        # midpoint parameter in each half to keep m*a_p fixed.
        mid=(a+b)//2
        for start,end in [(a,mid),(mid+1,b)]:
            if start>end:continue
            base=D(start+end)/2-2*p-1
            used=labels[:-1]+[alpha/base]
            val=score(start,end,used,widths+[0],L0=L,shape=[7]*(p-2)+[0],
                      discrete=(J,alpha+delta,power),wall=True)
            assert 0<val<A(c),(a,b,k,start,end,c,val)
            slack=A(c)-val.upper()
            if least is None or float(slack.lower())<least[0]:
                least=(float(slack.lower()),a,b,k,start,end,c)
            count+=1
        if i%500==0:print("verified",i,b,flush=True)
    print("subintervals",count,"smallest coefficient difference (display)",least,flush=True)


if __name__=="__main__":
    checks()
    large()
    small()
