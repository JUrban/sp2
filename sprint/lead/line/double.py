"""Exact scalar and balanced-cut tests for the two exceptional blocks."""
from itertools import combinations, combinations_with_replacement, permutations
from fractions import Fraction as F
C=F(2,3)
KNOTS=[F(i,10) for i in range(11)]
COST=(0,1,4,9,17,26,37,50,69,91,100)

def f(t):
 i=min(int(10*t),9)
 return (COST[i]+(COST[i+1]-COST[i])*(10*t-i))/100

def p(t,a=F(5,9)):
 z=t*(1-t)
 return 4*a*(a+2)*z/(a*(a+4)+16*z)

def scalar():
 a=F(5,9)
 b=F(16,9)
 for t in KNOTS:
  assert f(t)>=t*t
 assert 50*(a+4*F(98,100)-4)>=F(7,10)*C*50
 for m,v in [(F(895,1000),a),(F(4,5),b)]:

  assert (v+4*m)*(p(m) if v==a else min(p(m),p(m,b)/2))>C*m*m
 for j in range(800,900):
  t=F(j,1000);u=t+F(1,1000)
  assert t-f(t)<=F(8,3)*(1-u)*p(u)/u
 for t in KNOTS[:9]:
  assert f(t)-t*t>=max(0,(t*t-F(8,3)*p(t))/4)
 for t in KNOTS[:10]:
  assert f(t)-t*t>=max(0,(t*t-F(7,10)*p(t))/50)
 for j in range(895,980):
  l=F(j,1000);u=l+F(1,1000);lower=4*(1-l)/(a+4*l);upper=F(10)
  for t in [x for x in KNOTS if x<u]+[u]:
   x=t*t-(a+4*l)*p(t)/C
   y=f(t)-t*t-4*(1-l)*p(t)/C
   if x>0:upper=min(upper,y/x)
   elif x<0:lower=max(lower,y/x)
   else:assert y>=0
  assert lower<=upper,(j,lower,upper)
 print("Scalar inequalities passed")

EDGES = tuple(combinations(range(5), 2))
CUTS = tuple(tuple(int((i in s) != (j in s)) for i, j in EDGES) for s in EDGES)
def mask(x):
    q = [COST[min(x[j] - x[i], 20 - x[j] + x[i])] for i, j in EDGES]
    loss = 600 - sum(q)
    assert loss >= 0
    answer = 0
    for bit, cut in enumerate(CUTS):
        if any(2 * (a - 100*b) > loss for a, b in zip(q, cut)):
            continue
        if 2*sum(a for a,b in zip(q,cut) if not b) > 3*loss:continue
        answer |= 1 << bit
    return answer


def main():
    allowed = {x: mask((0,) + x)
               for x in combinations_with_replacement(range(21), 4)}
    count = 0
    for x in combinations_with_replacement(range(20), 4):
        for perm in permutations(range(4)):
            v = list(x)
            good = allowed[x]
            for i in perm:
                v[i] += 1
                if i < 3 and v[i] > v[i+1]:
                    break
                good &= allowed[tuple(v)]
            else:
                assert good, (x, perm)
                count += 1
    assert count == 20**4
    print("Rounding check passed for", len(allowed), "vertices and", count, "simplices")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are active")
    scalar()
    main()
