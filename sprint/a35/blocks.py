"""A three-row certificate on each block of dimensions. See blocks.md."""
from check import A,ctx,propose,components
from decimal import Decimal
from pathlib import Path
import json
import sys
if not __debug__:
    raise RuntimeError("Enable assertions")

def curvature(lo,hi,k,m,lower,upper,full=False):
    """Upper bound on second log derivative of a positive weighted edge sum."""
    nodes=[0,k,m]
    rates=[]
    for a in range(1,4):
        if lower[a]==upper[a]:
            continue
        x,y=lower[a],upper[a]
        numerator=[(x-a-3,y-a-3)]
        for r in (1,2):
            numerator.extend([(x+nodes[r]-a-r,y+nodes[r]-a-r)]*2)
        denominator=[(2*x-2*a,2*y-2*a),(2*x-2*a+2,2*y-2*a+2)]
        for t in (1,2,3):
            if t!=a:
                for e in (0,1):
                    denominator.append((x+lower[t]-a-t+e,y+upper[t]-a-t+e))
        def deriv(factors,endpoint,p):
            n=(lo,hi)[endpoint]
            assert all(lo+pair[0]>0 and pair[1]>=pair[0] for pair in factors)
            return sum(A(1)/(n+pair[endpoint])**p for pair in factors)/2
        d0=deriv(numerator,1,1)-deriv(denominator,0,1)
        d1=deriv(numerator,0,1)-deriv(denominator,1,1)
        d2=deriv(denominator,0,2)-deriv(numerator,1,2)
        if full:d2=d2.max(deriv(numerator,0,2)-deriv(denominator,1,2))
        rates.append((d0,d1,d2))
    low,high,second=rates[0]
    for a,b,q in rates[1:]:
        low=low.min(a)
        high=high.max(b)
        second=second.max(q)
    if full:
        rate=abs(low).max(abs(high))
        return rate,second+rate*rate
    return second+(high-low)**2/4

def compute(lo,hi,args,v=None):
    n,k,m=args[:3]
    assert 2000<=lo<=n<=hi and lo<hi
    if v is None:
        v=propose(args)
    lower=[0]+[min(t[a] for t in v) for a in range(3)]
    upper=[0]+[max(t[a] for t in v) for a in range(3)]
    size=max(sum(t) for t in v)
    assert 3*(size+3)<=lo-6
    def metrics(x):
        root,rank,total,norm=components(x,k,m,v)
        assert total>0 and norm>0
        return (root**2/(rank*norm)).log(),(A(total)/(norm<<72)).log()
    a0,q0=metrics(lo)
    a1,q1=metrics(hi)
    return [a0,a1,q0,q1,A(size+9)/(lo-7)**2,curvature(lo,hi,k,m,lower,upper)]

def witness(lo,hi,args):
    values=compute(lo,hi,args)
    def round_up(x,shift):
        return str(Decimal(x.str(25,radius=False))+Decimal(shift))
    return dict(lo=lo,hi=hi,args=args,
                proof=[round_up(x,d) for x,d in zip(values,
                       ('1e-6','1e-6','-1e-10','-1e-10','1e-16','1e-18'))])

def bounds(row,verify=True,*,vector=None):
    ctx.prec=150
    lo,hi=row['lo'],row['hi']
    a0,a1,q0,q1,B,C=map(A,row['proof'])
    if verify:
        x,y,z,t,b,c=compute(lo,hi,row['args'],vector)
        assert x<a0 and y<a1 and z>q0 and t>q1 and b<B and c<C
    # The sharper log-coordinate interpolation uses the same endpoint data.
    l,h=lo-7,hi-7
    M=B*l*l
    assert row['args'][1]>=2 and 2*M<l
    cap=(l-2*M)/(l+2*M)
    assert M/(l+M)<cap and (2*M+1)/(l+2*M+1)-M/(2*(h+M))<cap
    length=(A(h)/l).log()
    left=A(l).sqrt()*q0.exp()
    right=A(h).sqrt()*q1.exp()
    for n in range(lo,hi+1):
        alpha=(A(n-7)/l).log()/length
        P=((1-alpha)*a0+alpha*a1).exp()
        lam=((1-alpha)*left+alpha*right)/A(n-7).sqrt()
        s=lam-(1-lam)*2/n
        assert A(1)/2<s<1
        yield n,(A(n)/2+1)*P*((1-s)/2)**(A(n)/2)/A('1.885')

def output(x):
    y=Decimal(x.str(22,radius=False))*Decimal('1.00000000001')
    up=f'{y:.12E}'
    assert 0<x<A(up)
    return up

def stream(path,verify=True):
    prev=None
    for line in Path(path).read_text().splitlines():
        row=json.loads(line)
        for n,b in bounds(row,verify):
            assert prev is None or n==prev+1
            prev=n
            yield n,output(b)

if __name__=="__main__":
    path=Path(__file__).with_name("blocks.jsonl")
    count=0
    for n,value in stream(path):
        count+=1
        if n%2048==0 or n in (14000,15000,20000,22000,30000,40000,50000,60000):
            print(n,value,flush=True)
    print("verified",count)
