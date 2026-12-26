"""Recompute the integer inequalities in a16/MIXED.md independently."""
from itertools import product
from pathlib import Path
from math import comb
from fractions import Fraction as F
import json
from two import K

M=32768
if not __debug__:
    raise RuntimeError("Enable assertions")


def load(name):
    def fail(_):
        raise ValueError("Non-integer data")
    return json.loads((Path(__file__).parents[1]/"a16"/(name+".json")).read_text(),
                      parse_float=fail, parse_constant=fail)


def poly(n,i,c):
    return sum(a*K(n,j,i) for j,a in enumerate(c))


def short():
    rows={
        20:([F(v,185) for v in (185,147,64,21,3)],290,0),
        24:([F(v,112) for v in (112,112,35,28,8,4,1)],4096,0),
        25:([1,F(155,357),F(65,204),F(15,136),F(5,68),F(23,1428),F(25,2856),0,0,0,F(1,2856)],5874,8192),
        26:([1,F(25,42),F(1,3),F(45,256),F(1,12),F(1,28),F(1,84),F(17,5376),0,0,0,F(1,5376)],10435,16384),
        27:([1,F(22,35),F(50,147),F(4,21),F(11,126),F(5,126),F(19,1470),F(1,294),0,0,0,F(1,2205)],18189,24576)}
    for n,(c,L,H) in rows.items():
        assert min(c)>=0 and c[0]==1
        for i in [0,*range(8,n+1,2)]:
            v=poly(n,i,c)
            if n==25:
                v+=F(10240,357)*(30*(i==0)-30*(i==24)-(i==20))
                v+=F(20480,119)*((i==0)-(i>=22))
            assert v<L+1 if i==0 else v<=0
        if n<25:
            continue
        def cap(k):
            return 2**k if 2**k<=L else min(L,2**(k-1))
        assert max(cap(i)+cap(j) for i in range(n+1) for j in range(n-i+1))<=H
        if n==27:
            assert H<=M and 2*H<51108
        r=2**(28-n)
        for word in product(range(4),repeat=r):
            x=[i for i,b in enumerate(word) if b&1]
            y=[i for i,b in enumerate(word) if b&2]
            if not x or not y or any((i^j).bit_count()==1 for i in x for j in y):
                continue
            assert sum([0,L,L,H][v] for v in word)<=M
    print("Short codes and all support pairs for t = 25, 26, 27 verified")


def split():
    assert 64412*30**14 < M*32**14
    assert 51107*31**14 < M*32**14 < 51108*31**14
    table=load("split")
    for t in (8,12,16,20):
        k=28-t
        r=(32-t)//4
        def empty(extra,u):
            assert t!=12
            w,Z=extra
            assert type(w) is int and w>=0
            d=[[F(v,1000) for v in row] for row in Z]
            h=r//2
            assert all(len(row)==h for row in Z) and len(d)==2
            if t==20:
                # Enumerate all eight-cube edges. Distances are to the nearer endpoint.
                edges=[(i,i^(1<<j)) for i in range(256) for j in range(8) if i>>j&1]
                def I(j,a,b):
                    return sum(min(x.bit_count() for x in e)==a and
                               min((x^(2**j-1)).bit_count() for x in e)==b for e in edges)
                assert [I(j,0,0) for j in range(k+1)]==[8,1]+[0]*7
                assert [I(j,1,1) for j in range(r,k+1)]==[6]+[0]*5
                C=max(2*i*(7-i)*290**2 for i in range(8))
                num=1024
                shells=[8]
            else:
                def I(j,a,b):
                    return sum(comb(j,l)*comb(k-j,a-l) for l in range(a+1)
                               if b==a+j-2*l)
                def f(n):
                    return 2*comb(n,2)//3 if t==8 else 32*comb(n,2)
                C=max(2*f(i)*f(k-i) for i in range(k+1))
                assert C=={8:1800,16:460800}[t]
                num=2**k
                shells=[comb(k,a) for a in range(h)]
            e=[[w*(F(num,2)-2*sum(x*y for x,y in zip(row,shells))+
                    sum(x*y*I(j,a,b) for a,x in enumerate(row) for b,y in enumerate(row)))
                for j in range(k+1)] for row in d]
            e.append([F(-2*w*u*(M-u)*I(j,h,h),C) for j in range(k+1)])
            return e

        count=0
        for hi,rows,*tail in table[str(t)]:
            assert len(tail)<=1
            lo=16384+count
            assert type(hi) is int and lo<=hi<=32206
            E=empty(tail[0],hi) if tail and tail[0] is not None else [[0]*(k+1)]*3
            for p,q,x,y,z in rows:
                assert all(type(v) is int for v in (p,q,x,y,z))
                assert 0<=p<=t and 0<=q<=k and (not z or p==0)
                assert min(x,y)>=0 and x*y>=z*z
            def entry(s,i,j):
                return E[s][j]+sum(row[s+2]*K(t,row[0],i)*K(k,row[1],j)
                                   for row in rows)*(2 if s==2 else 1)
            diag=[entry(s,0,0) for s in (0,1)]
            off=[max(entry(s,i,j) for i in range(t+1) for j in range(k+1)
                     if i+j>=8 and (i+j)%2==0) for s in (0,1)]
            c=max(entry(2,0,j) for j in range(r,k+1))
            for u in range(lo,hi+1):
                v=M-u
                assert (v*(diag[0]+(u-1)*off[0])+u*(diag[1]+(v-1)*off[1])+u*v*c)<0
                count+=1
        print("Split",t,"all",count,"integer sizes verified")
        assert count==32206-16384+1


def low():
    bad={10,14,18,20,22}
    for i in [0,*range(8,24,2)]:
        f=poly(23,i,[40,40,19,9,3,1])
        assert f<=40*2048 if i==0 else f<=-64*(i in bad)
    # The slack is convex quadratic in a for each b on each of the
    # positive ranges. Check endpoints and the integers around the vertex.
    r=F(51108,32)
    for b in range(1,2049):
        def slack(a):
            var=(b-r)**2+((a-r)**2 if a else 0)
            mean=b-r+(a-r if a else 0)
            cost=F(5,8)*(a*(2048-a)+(a<=1024)*b*(2048-b))
            return 160*(a+b)+F(101,100)*var+F(1,10)*(a-b)**2-610*mean-cost
        assert slack(0)>=0
        for left,right in ((1,min(b,1024)),(1025,b)):
            if left>right:
                continue
            A=F(101,100)+F(1,10)+F(5,8)
            B=160-F(202,100)*r-F(1,5)*b-610-F(5,8)*2048
            x=-B//(2*A)
            assert all(slack(a)>=0 for a in (left,right,x,x+1) if left<=a<=right)
    table=load("low")
    for t in (7,11,15,19,23):
        k=28-t
        rows=table[str(t)]
        for p,q,s,w in rows:
            assert all(type(v) is int for v in (p,q,s,w))
            assert w>=0 and 0<=q<=k
            assert (t==23 and p==-1 and q==s==0) or (0<=p<=t and abs(s)<=(p==0))
        def val(i,j):
            x=0
            for p,q,s,w in rows:
                if p>=0:
                    x+=w*K(k,q,j)*(s if i is None else K(t,p,i))
                elif j==0:
                    x+=w*(F(-1,10) if i is None else
                          F(111,100)-(i in bad)+(i==0)*(160-F(101,100)*r))
            return x
        off=[val(i,j) for i in range(t+1) for j in range(k+1) if i+j>=8 and (i+j)%2==0]
        off.extend(val(None,j) for j in range(k+1) if t+(4*j if j else 8)>=31)
        assert max(off)<0 and val(0,0)+51107*max(off)<0
    print("All separation 31 certificates verified")


if __name__=="__main__":
    short()
    split()
    low()
