"""Independent check of the optional parabolic obstruction.

All cap choices are examined in Arb. The final linear comparisons use
outward rounding to a 2**-70 mesh followed by exact integer arithmetic.
"""
import ast
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from params import A, C, Q, ball, literal, folder, m

caps = [(ball(Q(x)),ball(Q(y))) for x,y in literal("caps.py","classic")]
caps += [(ball(Q(x)),ball(Q(y))) for x,y,_ in literal("capvals2.py","rows")]
assert len(caps)==761
assert all(x<y and e>f for (x,e),(y,f) in zip(caps,caps[1:]))
strings = [n.value for n in ast.walk(ast.parse((folder/"green.py").read_text()))
           if isinstance(n,ast.Constant) and isinstance(n.value,str)]
words, = (s.split() for s in strings if len(s.split())==36)
f = [ball(Q(u)) for u in words]
D = A("2.03025")
a = A(".63776")
b = A(".0258")
x = A(".6133")
g = (1+(1+D*D).sqrt()-D)/4
r = g+b
i = C(0,1)
grid = 2**70

def down(v):
    value = int((v*grid).lower().floor().unique_fmpz())
    assert value <= (v*grid).lower()
    return value


def cap_lines():
    # log kx + 1 - kx is always <= -I_-(kx).
    high = A("2.5")
    size = 8192
    step = (high-g)/size
    rows = [(X,Y,Y+X.log()) for X,Y in caps]
    table = []
    for j in range(size+1):
        left = g+j*step
        k = left+g
        shift = 1+k.log()
        best = A(0)
        for X,Y,Z in rows:
            t = k*X
            if t>=1:
                # The remaining penalties equal the cap errors and decrease.
                best = max(best,Y.lower())
                break
            best = max(best,(shift+Z-t).lower())
        y = best.exp()
        z = y/(left+step) if j<size else A(0)
        table.append((grid*down(y),down(z)))
    return table


def integral(z):
    # The smaller of the two Joukowski roots is selected by a proof of |u|<1.
    v = i*(1-z*z).sqrt()
    u = z+v
    if not abs(u)<1:
        u = z-v
    assert abs(u)<1
    value = -f[0]*(2*abs(u)).log()
    power = u*u
    for j in range(1,len(f)):
        value -= f[j]*power.real/(2*j)
        power *= u*u
    return value


def potential(w,theta=None):
    k = a/(2*b)
    def pair(center,radicand):
        halfgap = i*radicand.sqrt()
        return integral(center-halfgap)+integral(center+halfgap)
    numerator = pair(-i*k,k*k-(w+r)/b)
    if theta is None:
        denominator = pair(i*k,k*k+(w-r)/b)
    else:
        denominator = integral(i*(a/b)-theta.cos()) - f[0]*A(2).log()
        denominator -= sum(f[j]*(2*j*theta).cos()/(2*j) for j in range(1,len(f)))
    return numerator-denominator


def constants(nodes):
    assert g>A(".3") and g*A(".3184")>A(".09")
    assert 1+A(".3184").log() < -A(".09") and 1+A(6).log()<3
    assert A(1)/m+(20/A(".3184")).log()+A(1)/(3*m) < 10
    assert (10*A(m).sqrt()).log()/m < A("1e-7")
    # h=1 in B(t), including the zero option
    vals=[A(0)]
    for X,Y in caps:
        s=(1+g)*X
        vals.append(Y+1-s+s.log() if s<1 else Y)
    assert all(v+(1+b).log() < A(".08") for v in vals)
    def deriv(q):
        return (a+2*b)/q+((a+b)/q)**2
    bound = deriv(g)+2*b/g+(b/g)**2
    bound += sum(abs(v)*(2*j+deriv(2*g)+b/a+(b/a)**2) for j,v in enumerate(f))
    assert bound<25
    assert A(25)*(A.pi()/(2*nodes))**2/8 < A("2e-6")
    print("second derivative", bound.str(15),flush=True)
    U=potential(C(x))
    for d,threshold in [(D,".000043"),(A("2.03"),".000172")]:
        shift = (1+d*d).sqrt()/2 - 2*g
        val = U-2*(1+shift/(2*x)).log()
        assert val>A(threshold)
        print("real point",val.str(15),flush=True)


def check():
    nodes=2048
    constants(nodes)
    table=cap_lines()
    assert all(y>0 and z>=0 for y,z in table)
    worst = grid**2
    for j in range(nodes+1):
        theta = A.pi()*j/(2*nodes)
        s = theta.sin()
        t = b*s*s
        w = C(g+t,a*theta.cos())
        upper = -down(-abs(w)*(potential(w,theta)-A(".000012")).exp())
        floor_t = max(0,down(t))
        gap = min(y+floor_t*z for y,z in table)-upper*grid
        assert gap>0,(j,gap)
        worst = min(worst,gap)
    print("slit mesh", nodes+1, len(table), "minimum exponential slack",
          (A(worst)/grid**2).str(15))

if __name__=="__main__":
    check()
