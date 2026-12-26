"""Finite inequalities for the parity distance 24 refinement."""
from itertools import combinations, combinations_with_replacement
from math import prod
from fractions import Fraction as F
from supports import caps, mask, V

if not __debug__:
    raise RuntimeError("Enable assertions")


def profile():
    for s in combinations_with_replacement(range(5),6):
        if not 1<=sum(s)<=4 or s[-1]==4:
            continue
        if s.count(1)==4:
            assert 1-4*F(2,4)+6*F(4,16)-4*F(8,64)==0 and F(16,64)<=F(1,4)
        elif sum(s)==1 or s[-1]==3 and sum(s)==3:
            assert abs(prod(1-F(x,2) for x in s))==F(1,2)
        else:
            assert abs(prod(1-F(x,2) for x in s))<=F(1,4)


def cube():
    # For A in the five-cube, compute the minimum size of its closed
    # neighborhood among downsets with the given cardinality.
    downsets=[0,1]
    for j in range(5):
        downsets=[a|(b<<(2**j)) for a in downsets for b in downsets if not b&~a]
    assert len(downsets)==7581
    B=[sum(1<<j for j in range(32) if (i^j).bit_count()<=1) for i in range(32)]
    for s in downsets:
        ne=0
        for i in range(32):
            if s>>i&1:
                ne|=B[i]
        a=s.bit_count()
        for b in range(33-ne.bit_count()):
            assert a*a+b*b>=46*(a+b)-720
            assert 5*(a*a+b*b)>=366*(a+b)-6592


def large_pair():
    N=2048
    # In each orientation put t=x+u >= y+v, x>=u.
    # Bound y by the transversal estimate from u and v by that from x.
    Fmax=[min(N*(5*N-2*i)//(5*N+30*i), 5*N*(N-i)//(2*N+30*i))
          for i in range(N+1)]
    H=5045
    for t in range((H+3)//4,N+1):
        # 5120 * lower bound on E(alpha^2+beta^2), times 64.
        L=max(0,5*(46*t-720*64),366*t-6592*64)
        W=(H+1)//2-t
        for x in range((t+1)//2,t+1):
            u=t-x
            y0=max(0,H-4096-x)
            v0=max(0,H-4096-u)
            if y0>Fmax[u] or v0>Fmax[x] or W>Fmax[u]+Fmax[x]:
                continue
            v=max(v0,W-Fmax[u])
            y=max(y0,W-v)
            # Necessary inequality L/(5120*64)+32*(v*x^2+y*u^2)/(5N^3) <= t/N.
            assert L*N**3+32*1024*64*(v*x*x+y*u*u)>t*5120*64*N**2
    from supports import limit
    assert max(4096+a+limit(a) for a in range(2985,4097))<=9140
    assert max(2984+6144,H-1+4096)==9140
    assert 4*9140==36560
    assert 2*8192+9140+5120+4096<36560
    print("Combined large sides below",H)


def golay_extension():
    from two import K
    assert [K(22,3,i-1) for i in (4,8,12,16,20)]==[512,0,0,0,-512]
    for dim,target in [(10,18),(11,6)]:
        def g(i):
            return 6*K(24,2,i)+K(24,4,i)
        assert [g(i) for i in (8,12,16)]==[-6]*3
        assert 2*g(0)+(2**dim-2)*(-6)==target*2**dim
    for i in range(25):
        H=K(24,1,i)+K(24,3,i)
        if i%2:
            assert H**2>=352+12*(24-2*i)**2
        if i%4==2:
            assert H**2>=32**2
        if i in (4,20):
            assert H==512 or H==-512
    assert min(1024*(352+12*24),512*32**2,4*512**2)>=2**23//16
    assert 5*3277>2**14 and 4*2048==8192
    assert F(1,16)+F(15,16)*F(3277,2**14)>F(1,4)


def small_opposite():
    c=caps()
    E=[x for x in V if x.bit_count()%2==0]
    B=[max(c[mask(S)] for S in combinations(E,k)) for k in range(7)]
    B.extend([B[6]*7//6,B[6]*8//6])
    opt=0
    for i in range(9):
        for j in range(9-i):
            for l in range(i+1):
                for r in range(j+1):
                    for a in range(i-l+1):
                        for b in range(j-r+1):
                            if a*b and a+b>2:
                                continue
                            v=min(B[i],3276*i+820*(a+l))+min(B[j],3276*j+820*(b+r))
                            v+=1024*(i+j)-512*(l+r)+4096*(8-i-j)
                            opt=max(opt,v)
    print("Heavy labels with small opposite slices",B,"maximum",opt)
    assert opt==36348

if __name__=="__main__":
    profile()
    cube()
    large_pair()
    golay_extension()
    small_opposite()
