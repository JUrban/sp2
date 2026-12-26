"""Reprove all three correction bounds at 3000..65536 from a35 integer v alone.

No angular auxiliary vectors, radial tests, CSV or stored endpoint enclosures.
Only the a35 JSON files giving label parameters and proposed integer data enter.
"""
import json,lzma
from functools import cache
from itertools import accumulate
from math import isqrt
from pathlib import Path
from flint import arb as A,ctx

if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec=128
root=Path(__file__).resolve().parents[2]/"a35"
gamma=((2*A.pi()).log()-1)/2
targets=[A(s) for s in ("2.8375","2.86","2.90")]

def proposal(source,row):
    n,k,m=row["args"][:3]
    path=root/"vectors"/source/(str(n)+".xz")
    with lzma.open(path,"rb") as f:
        N,K,M,_,runs,*_=json.load(f)
    assert all(type(u) is int for u in (k,m)) and (n,k,m)==(N,K,M)
    v={}
    for i,j,h,seq in runs:
        assert all(type(u) is int for u in (i,j,h))
        seq=accumulate(accumulate(accumulate(seq)))
        for r,t in enumerate(seq,i):
            assert r>=k>=j>=m>=h>=0 and type(t) is int and t>0
            assert (r,j,h) not in v
            v[r,j,h]=t
    assert v
    return k,m,v

def endpoint(n,k,m,v):
    # H_N(t), via the difference of two binomial coefficients
    @cache
    def harmonic(N,t):
        out=A.bin_uiui(N+t-1,t)
        if t>=2:out-=A.bin_uiui(N+t-3,t-2)
        assert out>0
        return out
    R=n-6
    U=2*k+n-3
    V=2*m+n-5
    rank=harmonic(n-1,k)*harmonic(n-3,m)*(U*U-V*V)/(U*U-(n-5)**2)
    @cache
    def bottom(j,h):
        y,z=2*j+n-4,2*h+n-6
        return harmonic(n-2,j)*harmonic(n-4,h)*(y*y-z*z)/(y*y-R*R)
    @cache
    def top(i):
        x=2*i+n-2
        return harmonic(n,i)/((x*x-(n-4)**2)*(x*x-R*R))
    def entry(x,y,z):
        # Product of the two opposite directed residues.
        num=(x+R)*(x+2-R)*(((x+1)**2-U*U)*((x+1)**2-V*V))**2
        den=4*x*(x+2)
        for t in (y,z):
            den*=(x*x-t*t)*((x+2)**2-t*t)
        assert num>0 and den>0
        return isqrt((num<<100)//den)
    total=A(0)
    norm=weight=0
    for (i,j,h),t in v.items():
        x,y,z=2*i+n-2,2*j+n-4,2*h+n-6
        D=top(i)*bottom(j,h)*((x*x-y*y)*(x*x-z*z))
        total+=t*D.sqrt()
        norm+=t*t
        if w:=v.get((i+1,j,h)):weight+=t*w*entry(x,y,z)
        if w:=v.get((i,j+1,h)):weight+=t*w*entry(y,x,z)
        if w:=v.get((i,j,h+1)):weight+=t*w*entry(z,x,y)
    assert weight>0 and total>0 and rank>0
    return (total**2/(rank*norm)).log(),A(weight)/(norm<<49)

def certify(l,h,k,m,v):
    assert l>=3000 and h>l and k>=2
    L,H=l-7,h-7
    M=max(sum(t) for t in v)+9
    assert 3*(M-6)<=l-6 and 2*M<L
    cap=A(L-2*M)/(L+2*M)
    assert A(M)/(L+M)<cap and A(2*M+1)/(L+2*M+1)-A(M)/(2*(H+M))<cap
    a,b=endpoint(l,k,m,v)
    c,d=endpoint(h,k,m,v)
    den=(A(H)/L).log()
    left=A(L).sqrt()*b
    right=A(H).sqrt()*d
    for n in range(l,h+1):
        t=(A(n-7)/L).log()/den
        q=((1-t)*left+t*right)/A(n-7).sqrt()
        assert 0<q<A(".95")
        s=q-2*(1-q)/n
        x=(1-t)*a+t*c+(A(n+2)/A("3.76")).log()+n*(gamma+((1-s)/2).log()/2)
        r=A(n).root(3)
        y=A(n).log()/r
        yield n,[x/r,x/r+y/8,x/r+y/3]

def run():
    want=3000
    for source,stop in [("radial_blocks",13999),("blocks",65536)]:
        worst=[(0,0)]*3
        count=vertices=0
        for line in (root/(source+".jsonl")).read_text().splitlines():
            if want>stop:break
            row=json.loads(line)
            k,m,v=proposal(source,row)
            count+=1
            vertices+=len(v)
            for n,xs in certify(row["lo"],row["hi"],k,m,v):
                assert n==want
                want+=1
                for i,(x,y) in enumerate(zip(xs,targets)):
                    assert x<y,(n,x,y)
                    worst[i]=max(worst[i],(float(x.upper()),n))
            if count%50==0:
                print(source,"through",n,vertices,"vertices",flush=True)
        assert want==stop+1
        print(source,count,"blocks",vertices,"vertices",worst,flush=True)

if __name__=="__main__":run()
