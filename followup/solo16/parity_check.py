"""Exact comparisons in the first-gap integrality theorem, parity.md."""
from fractions import Fraction as Q
from even_check import need
from seven_check import P, harmonics, a2, a4

c,b,d=harmonics(Q(1,16))
R=max(b/a2,d/a4)
diag=Q(15,16)
off=Q(3,64)
alpha=Q(243,1190)
beta=Q(1188,35)
n=2144
F=53100
Z=Q(n*(2160-n),3072)+Q(F,4096)

def residue():
    def lower(l,f):
        budget=Q(n*(2160-n),3072)+Q(f,4096)
        upper=(c*l*l-diag*l+R*budget+Q(f,1024))/off
        low=l*l-16*l-4*upper-f
        return 1+l+Q(f,2)+low/72+(l*(l-1)-upper-low-f)/240
    # lower(n+h,F+k)-65536 is a quadratic in h plus a linear term in k
    b0=lower(n,F)-65536
    b2=(lower(n+2,F)-2*lower(n+1,F)+lower(n,F))/2
    b1=lower(n+1,F)-lower(n,F)-b2
    a1=lower(n,F+1)-lower(n,F)
    need(min(b0,b1,b2,a1)>0)
    print('Parity contradiction coefficients',b0,b1,b2,a1)
    need(Q(1,15)-Q(1,25)==Q(1,36)*(1-Q(1,25)))
    print('Strict bounds on ordered fractional pairs and harmonic error',F,Z)

def link():
    def val(t):
        p=P(15,Q(t))
        return alpha-Q(189,10)*p[3]-Q(1296,85)*p[4]
    vals=[val(t) for t in (-1,Q(-1,3),0,Q(1,3),1)]
    need(vals==[Q(27,7),0,0,1,-beta])
    print('Link polynomial PASS',*(str(x) for x in vals))

def test(m,t,step=None):
    k=min(m-1,(m+beta)/(2-alpha))
    V=min(b*b/a2+d*d/a4,R*((diag+off*k)/m-c))
    a=n*c-diag-off*t
    need(a>0 and a*a>V*Z)
    if step:
        need((2-alpha)*t/2-beta>=step-1)
    print('For size >=',m,'mean contact degree >',t,'gap',a*a-V*Z)

def subsets():
    test(1,56,17)
    test(17,177,120)
    test(120,216,160)
    test(160,Q(439,2),164)
    test(164,220)
    test(5,124)
    test(9,155)
    need(182*(182+110)>=F)
    need(164*324>=F and 2*164-323>=5 and 220+124>2*164)
    need(165*322>=F and 2*165-321>=9 and 220+155>2*181)
    print('Intersection contradictions PASS')

if __name__=='__main__':
    residue()
    link()
    subsets()
