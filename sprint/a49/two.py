"""Independent integer check of the full two-stock bounds and a refinement."""
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
from itertools import product, permutations, combinations_with_replacement
from functools import cache
import json

if not __debug__:
    raise RuntimeError("Enable assertions")


@cache
def K(n,j,i):
    """Three-term recurrence from (1-x^2) times the derivative."""
    if j==0:
        return 1
    if j==1:
        return n-2*i
    num=(n-2*i)*K(n,j-1,i)-(n-j+2)*K(n,j-2,i)
    assert num%j==0
    return num//j


def three_point():
    data=json.loads(Path(__file__).with_name("triples.json").read_text())
    u,w,blocks=(data[k] for k in ("unit","weights","blocks"))
    assert type(u) is int and u>0
    assert len(w)==14 and all(type(x) is int and x>=0 for x in w)
    assert len(blocks)==15
    L=[0]+list(range(8,29,2))
    gram=[]
    for t,M in enumerate(blocks):
        I=[i for i in L if min(i,28-i)>=t]
        assert all(len(row)==len(I) and all(type(x) is int for x in row) for row in M)
        gram.append({(i,j):sum(r[a]*r[b] for r in M)
                     for a,i in enumerate(I) for b,j in enumerate(I)})

    def kernel(t,i,j,k):
        r=(i+j-k)//2
        # Among the t disjoint pairs, h join 10 to 01, the rest 11 to 00.
        return factorial(t)*sum((-1)**h*factorial(h)*factorial(t-h)
                 *comb(i-r,h)*comb(j-r,h)*comb(r,t-h)*comb(28-i-j+r,t-h)
                 for h in range(t+1))

    for i,j,k in combinations_with_replacement(L,3):
        if i+j<k or i+j+k>56:
            continue
        a=sum(M.get((x,y),0)*kernel(t,x,y,z) for x,y,z in set(permutations((i,j,k)))
              for t,M in enumerate(gram))
        if i==0:
            a+=u+sum(v*(K(28,h,j)-4*(h==12)) for h,v in enumerate(w,1))
        if k==0:
            top=a
        else:
            assert a<=0,(i,j,k,a)
    assert 0<4*w[11]<u
    def bound(m):
        return top//(u+(m-4)*w[11])
    print("Three-point caps for m = 0, 4, 15:",*(bound(i) for i in (0,4,15)))
    assert bound(0)<=32159 and bound(4)<=32135 and bound(15)<=32069
    return bound


def exceptional():
    # The rank-four quotient of the annihilator by all ones.
    levels=[]
    for low in ((),(1,),(1,2),(1,2,3),(1,2,4)):
        worst=10**9
        for free in product([1,-1],repeat=11):
            a=iter(free)
            Z=[28]+[(4 if j in low else 12)*(1 if j.bit_count()==1 else next(a))
                    for j in range(1,16)]
            def walsh(v,x):
                return sum(y if (x&j).bit_count()%2==0 else -y for j,y in enumerate(v))
            h=[walsh(Z,x) for x in range(16)]
            if min(h)<0 or any(y%16 for y in h):
                continue
            H=[K(28,1,(28-y)//2)+K(28,3,(28-y)//2) for y in Z]
            classes=[walsh(H,x) for x in range(16)]
            assert all(y%16==0 for y in classes)
            worst=min(worst,max(classes)//16)
        levels.append(None if worst==10**9 else worst)
    print("Minimum largest odd cosets of radius three:",levels)
    assert all(v is None or v>=264 for v in levels)
    assert 2**23//264<32135


def caps():
    c=[1,F(4873,7105),F(432,1225),F(3481,15225),F(2,21),F(2321,40600),
       F(8,525),F(199,24360),0,0,0,0,F(1,3675),F(1,852600)]
    def f(i):
        return sum(y*K(28,j,i) for j,y in enumerate(c))
    assert f(0)==F(5636096,175)<32768 and all(f(i)<=0 for i in range(8,29,2))
    def h(i):
        return sum(y*K(28,j,i) for j,y in {0:1134,2:247,4:60,6:9,24:-6,26:-49}.items())
    assert all(h(i)>=1152*((i%4==0)+3968*(i in [0,28])) for i in range(29))
    other=55*2**22//7936
    # Inertia via direct enumeration of characters of the folded cube.
    def eigen(m):
        p=sum(2*(i.bit_count()+i.bit_count()%2)<m for i in range(2**(m-1)))
        return 2**(17-m)*min(p,2**(m-1)-p)
    assert max(map(eigen,range(3,18,2)))==26333
    assert f(0)//(1+c[4])<=29500
    H=[7*K(28,2,i)+K(28,4,i) for i in range(29)]
    assert H==H[::-1] and [H[i] for i in range(0,13,4)]==[23121,5393,401,-47]
    assert min(H[1::2])==-67
    exceptional()
    triple=three_point()
    def raw(k,odd,m,old):
        N=2**(27-k-odd)
        v=H[0]+(N-1-m)*H[8]+m*H[12]
        if old:
            if k==22 and odd and m<4:
                return max(2**23//264,f(0)//(1+c[4]))
            num=v-67*odd*N
            den=7*N*(1+odd)
            clique=max(1,1-((-num)//den))
            return min(f(0)//(1+c[12]*m),2**k//clique)
        if k+odd==23 and m<4:
            return max(2**23//264,f(0)//(1+c[4]))
        clique=max(1,1-((-v)//(7*N)))
        return min(f(0)//(1+c[12]*m),2**(k+odd)//clique,triple(m))
    for old in (True,False):
        bounds=[2**min(14,k) for k in range(16)]+[26333]
        for k in range(17,23):
            bounds.append(max(other,max(raw(k,odd,m,old) for odd in (0,1)
                                         for m in range(2**(27-k-odd)))))
        bounds.extend([int(f(0)) if old else triple(0)]*6)
        assert sorted(bounds)==bounds
        runner=max(bounds[i]+bounds[j] for i in range(29) for j in range(29-i)
                   if (i,j)!=(14,14))
        print("Original" if old else "Refined",bounds[17:24],runner)
        if old:
            assert bounds[17:24]==[29152,30654,31461,31885,32110,32171,32206]
            assert runner==32238
        else:
            assert runner<=32199


def small():
    for mu in range(1,29):
        d=(mu+3)//4
        V=sum(comb(28,k) for k in range((d-1)//2+1))
        assert F(2 if mu<=16 else 1,V*2**28)*F(mu,4)**14<F(32199,32768)
    assert sum(comb(28,k) for k in range(5))>2**14
    def graph(shift):
        poly=471
        basis=[sum(((poly>>(shift*(i-j)%14))&1)<<j for j in range(14)) for i in range(14)]
        for x in range(1,2**14):
            y=0
            for i,z in enumerate(basis):
                if x>>i&1:
                    y^=z
            assert x.bit_count()+y.bit_count()>=8 and (x.bit_count()+y.bit_count())%2==0
        return basis
    A,B=graph(-1),graph(1)
    assert all((A[i]>>j&1)==(B[j]>>i&1) for i,j in product(range(14),repeat=2))
    assert F(32768*8**14,2*4**28)==1


if __name__=="__main__":
    small()
    caps()
