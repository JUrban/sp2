"""Audit the scaled a57 graph estimates including all reported thresholds."""
from ast import parse, literal_eval, Assign, Constant, NodeTransformer
from intervals import LOG2,PI,asbox as R,log,cube_root
from recheck import source,verify

# Read only literal parameter lists. Keep the written decimals exact.
raw=(source/"uniform.py").read_text()


class DecimalStrings(NodeTransformer):
    def visit_Constant(self,node):
        if type(node.value) is float:
            return Constant(str(node.value))
        return node


def data():
    entries={}
    for node in parse(raw).body:
        if isinstance(node,Assign) and node.targets[0].id in ["samples","table","targets","simple"]:
            entries[node.targets[0].id]=literal_eval(DecimalStrings().visit(node.value))
    return entries


def audit():
    g=(log(2*PI)-1)/2
    params=data()
    S=params["simple"]
    assert S[0][0]==5000
    worst=R(0)
    for (n,p,L,w,row),m in zip(S,[e[0] for e in S[1:]]+[2*10**12],strict=True):
        assert n<m
        ratio,airy,b,d=verify(n,p,0,L,w,custom=list(map(R,row)) if row else None,scaled=True)
        gap=g-ratio*LOG2
        assert 2*gap*n>d
        for k in [n,m]:
            upper=airy+(k*gap+b+d*log(R(k)/n))/cube_root(k)
            assert upper<R("2.98"),(n,k,upper)
            if upper.hi>worst.hi:
                where=k
                worst=upper
    print("Maximum endpoint for cube-root estimate",where,worst)
    assert worst<R("2.97981")
    samples=params["samples"]
    table=params["table"]
    assert len(samples)==len(table)==8
    for (n,p,L,w,*mix),rounded in zip(samples,table,strict=True):
        ratio,airy,b,d=verify(n,p,0,L,w,*mix,scaled=True)
        rr,cc,bb,dd=map(R,rounded)
        assert ratio>rr and airy<cc and b<bb and d.lo==d.hi==dd.lo==dd.hi
        assert cc>0 and bb>dd and dd.lo>=0
        print("Scaled profile",n,p,"B upper enclosure",b,flush=True)
    for p,m,r in params["targets"]:
        n,q=samples[p-2][:2]
        assert n<=m and p==q
        rr,cc,bb,dd=map(R,table[p-2])
        margin=m*(rr-R(r))*LOG2-cc*cube_root(m)-bb-dd*log(R(m)/n)
        assert margin>0
        print("Threshold",m,r,margin)


if __name__=="__main__":
    audit()
