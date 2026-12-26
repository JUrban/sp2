"""Recompute both exponent tables with integer interval arithmetic only."""
from pathlib import Path
import sys
from data import terms
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"a52"/"product"))
from scalar import I,pi,log,log2,sq

# All masses in trillionths. Assemble slope directly from the raw pole data.
A=(pi*I(2135625)/10**6).cosh()
num=10**12+1480000000+2*200000000+5*37000000+4*sum(w for _,_,w in terms)
assert num==1114528823468
b=pi*num*3124226/(2*10**19*sq(A))
r=b.sqrt()
base=(log(pi)+log2-1)/(2*log2)
print("b",b.display(24),"base",base.display(22))
def audit(n,target,short):
    tau=sq(b)*n/2
    k=I(816 if short else 1850)*r/1000
    rem=(I(67)/20+log(tau)/2)/tau
    if short:
        assert tau>52900 and k<I(".002")
        eta=k+10*rem+42*b/5
        assert eta<I(".0032")
        # Compare phase exponents themselves in units of b^2.
        mid=-sq(1+k)/2+9*k/10
        left=-sq(1+eta)/2+9*eta/10+21*b/25
        assert (mid-left)*tau>log(I(2800)/99)+log(tau)/2
    else:
        eta=k+28*b+rem
        assert tau>5290 and eta<I(".005")
    rate=base+(b-b*eta)/(2*log2)
    assert rate>I(target)
    print("PASS",n,rate.display(22),"above",target)

for n,t in ((10**15,'.60440288013'), (2*10**15,'.604402881'),
            (10**16,'.60440288313'), (2*10**16,'.6044028833'),
            (2*10**20,'.60440288352')):
    audit(n,t,False)
for n,t in ((10**16,'.60440288415'), (2*10**16,'.60440288602'),
            (5*10**16,'.60440288719'), (10**17,'.60440288760'),
            (10**18,'.604402888'), (2*10**20,'.604402888049')):
    audit(n,t,True)

