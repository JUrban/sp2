"""Exact algebra and numerical margins for design.tex. Requires SymPy.

Run python -B check.py with assertions enabled in this directory.
All thresholds below are rational. Decimal literals inside inequalities
are read as rationals before evaluation.
"""

import re
import sympy as sp

Q = sp.Rational
t, z, s, r, q, h, d, C, Y, Z, A = sp.symbols("t z s r q h d C Y Z A")
checks = 0


def eq(x, y):
    global checks
    assert sp.cancel(x - y) == 0, sp.factor(x - y)
    checks += 1


def test(line, **values):
    global checks
    # All arguments are internal constant expressions.
    expr = re.sub(r"(?<![\w.])(\d+(?:\.\d*)?|\.\d+)", r"Q('\1')", line)
    good = eval(expr, {"__builtins__": {}, "Q": Q, "sqrt": sp.sqrt}, values)
    assert bool(good), (line, values)
    checks += 1


# Section 1. Row formula and pair sum.
a = s * (1 + s) / (1 - s)
f = sp.Poly((t + a) * (t - s) * (t + s / 2) ** 2, t)
m = [s**-4 + 2 * s**-2 - 1, -1, s**-2 + 1, -1, 2]
num = 4 - 10 * s - 9 * s**2 + 5 * s**3 + 3 * s**4 + s**5
eq(sum(f.nth(j) * m[j] for j in range(5)), num / (4 * (1 - s)))
test("15/10+12/10**(3/2)+5/100<10")
assert num.subs(s, 1 / sp.sqrt(10)) > 0
eq(
    (1 - t) * (4 * s**2 + 4 * t + 2 * (1 - s) * (s - t) * (1 - t)),
    2 * (1 - t * t) * ((1 - s) * t + s + s * s),
)
print("spherical identities", checks)

# Sections 3--5. Replace the polynomial in C,Y,Z with actual moments.
P = sp.Poly(((A + Z / 2 - C) ** 2 - (h - Y) ** 2) * (h - Y) ** 2, C, Y, Z)
mu = {
    (0, 0): 288,
    (1, 0): 0,
    (0, 1): 0,
    (2, 0): 18 * r,
    (1, 1): 18 * h,
    (0, 2): 18 * q,
    (2, 2): r * q + 2 * h * h,
    (0, 4): 3 * q * q,
}
pure = sum(P.nth(i, j, 0) * b for (i, j), b in mu.items()) + Q(3, 2) * (2 * q - Q(3, 4)) * q * q
psi = (
    q * (Q(51, 8) * d - Q(7, 8) * r + Q(9, 2) * d**2 + 3 * (d - r) ** 2)
    + (288 * A**2 + 72 * A + 18 * r + 2 - 108 * q) * h * h
    - 288 * h**4
)
eq((pure - psi).subs({q: 1 + d - r, A: Q(1, 4) + d / 2}), 0)
errors = (
    (A * A - 6 * h * h) * Y**2
    + 4 * A * h * C * Y
    + h * h * C**2
    - 2 * A * C * Y**2
    - 2 * h * C * C * Y
    + 4 * h * Y**3
    + C * C * Y**2
    - Y**4
)
zterms = A * Z * Y**2 - 2 * A * h * Z * Y - Z * C * (h - Y) ** 2 + Z * Z * (h - Y) ** 2 / 4
res = sp.Poly(P.as_expr() - errors - zterms, C, Y, Z)
assert set(res.monoms()) <= {(0, 0, 0), (0, 0, 1), (1, 0, 0), (0, 1, 0)}
test("sqrt(2.01+.0000001/16)<1.42")
test("4*.01+1.42*sqrt(.0000001)<.041")
test("18.041<4.25**2")
f = sp.Poly((t + Q(".6")) * (t - Q(".2504")) * (t + Q(".18")) ** 2, t)
assert f.nth(2) > 0 and all(f.diff().eval(x) > 0 for x in [Q(".9996"), Q("1.0004")])
test(
    "288*a0+a2*17.959*.9996-.01*a3*1.0004**(3/2)+2.99*.9996**2-f1>.04",
    a0=f.nth(0),
    a2=f.nth(2),
    a3=abs(f.nth(3)),
    f1=f.eval(Q("1.0004")),
)
test("288*.2502**2+72*.2502+18*.201+2<108*.798")
test("(.2502**2*1.0004+4*.2502*.0002*sqrt(.201*1.0004)+.0002**2*.201)*.041<.0027")
test("(.5004*sqrt(.201)*1.0004+.0004*.201*sqrt(1.0004)+.0008*1.0004**(3/2))*.01<.0023")
test("1.0004**2*.01<.0101")
test("288*.0002**2+18.041*1.0004<18.06")
test("sqrt(.201*1.0004)<.45")
test(
    "(.2502*1.42*1.0004+.5004*.0002*4.25*sqrt(1.0004)+.45*1.001*sqrt(18.06))*sqrt(.0000001)+.0000001*1.001**2/4<.0008"
)
test(".0159+1.0004*(51/8*.0004+7.5*.0004**2)<.0185")
for x, y in zip([".201", ".09", ".04"], [".09", ".04", ".026"]):
    test("(.9996-x)*(.875-.0024-3*x)*y>.0185", x=Q(x), y=Q(y))
test("4*sqrt(.03)<sqrt(3/2)")
print("triangle expansion and pairing", checks)
# Sum of error terms. Each decimal bound records a step in the text.
test("51/16+1.0004*(4.5+3)/2<7.1")
test("51/8*.0004-.969*.875+3*1.0004*.0308<-.75")
test(".01*(7*1.0004+.03)<.071")
test("4*sqrt(9.021*1.0004**2/8)<4.26")
test("3*4.26**2<54.45")
test(".01*(sqrt(.03)/6+.0004*sqrt(1.0004))<.00031")
test(".01*1.0004/sqrt(2)<.0071")
test(".0071**2<4*(56-54.45)*(.005-.00031)")
test(".041/16<.0026")
test("(.25+.0004/4)*sqrt(9.021*1.0004/2)<.54")
test(".041*(6*1.0004+.03)/8+(.041*1.001)**2*1.0004/(8*4*.007)<.1")
test("1.42*sqrt(.0000001)/4<.001")
test("1.42/2*sqrt(9.021*1.0004/2)<1.52")
test(".5004*sqrt(9.021/8)*4.25<2.3")
test("(sqrt(.0000001/8)+sqrt(9.021*1.0004))**2<9.1")
test("1.0004*1.01<1.011")
test("1.01*1.011+101*.0002**2*18.041<1.03")
test("1.01/4<.3")
test("9.1/4+sqrt(9.1*.3)<4")
test("sqrt(9.1*1.03)<3.1")
test("9/4+1.52+2.3+4<11")
test("1/32-1/8+20/(6*64*2)<-.06")
test(".54**2/(4*.06)<1.22")
test("-.75+.071+.005+.01+.001<-.66")
test("7.1+56+.1+11+1.22<76")
test("85.61/(.66-.25)<210")
print("sum of error terms", checks)

# Sections 6--7.
test("1+5/2*(1/2+8*.00004/3)<5/2")
test("4*.00004*1600<=.256")
test(".1+.055*12*sqrt(.256)<.435")
test("4*(3*.00016+16*.435*.00016**2)/(1-.435)<.0035")
test(".01+.055*12*sqrt(.0035)<.05")
test("4*(3*.00016+16*.05*.00016**2)/(1-.05)<.0021")
test("sqrt(.0021)+5*.00004<sqrt(.0022)<.05")
w = (1 + z) * (1 - 2 * z) * (6 * z + 5) / (8 * z + 5)
b = z**2 / (1 + z)
p = z - 5 * b
q = 3 * z + b
D = w * (Q(10, 7) * (q / 8) ** 2 + p**2 / 16)
d = 1 - (1 + 4 * z) ** 2 / (16 * (1 + z) ** 2)
den = 224 * (z + 1) * (8 * z + 5)
num = 3648 * z**4 + 7360 * z**3 + 9300 * z**2 + 5236 * z + 713
eq((15 - 9 * q) * w / 8 - w**2 * d - Q(15, 16) + 3 * z - D, z**2 * num / den)
eq(1 - Q(7, 5) * z - w, z**2 * (Q(".96") + Q("2.4") * z) / (1 + Q("1.6") * z))
at = lambda f: f.subs(z, t)
eq((1 + 2 * z + 2 * t) ** 2 / ((1 + z) * (1 + t)), 1 + q + at(q) + p * at(p) - 16 * b * at(b))
W, A, C = sp.symbols("W A C")
eq(
    W**2 / 96 - (W**2 + 2 * W * (-3 * A + C) + (-A - 5 * C) ** 2 - 16 * C**2) / 256,
    5 * (W - 3 * (-3 * A + C) / 5) ** 2 / 768 - (2 * A**2 + 2 * A * C + 3 * C**2) / 80,
)
coef = sp.Poly(num - Q(".45") * den, z)
test("a0-a1*.05-a3*.05**3>0", a0=coef.nth(0), a1=coef.nth(1), a3=coef.nth(3))
assert coef.nth(2) > 0 and coef.nth(4) > 0
for radius, dval in [(".05", ".35"), (".02", ".30")]:
    test("(1+1.4*x)*(10/7*((3+x/(1-x))/8)**2+(1+5*x/(1-x))**2/16)<D", x=Q(radius), D=Q(dval))
test("(.96+2.4*.05)/(1-1.6*.05)<1.2")
test("1.07/.95<1.13")
# S,B are nonnegative. Replace both by sqrt(S^2+B^2).
test("(2*2.5**2+2*2.5*1.13+3*1.13**2)/80+.41*.35**2+.35*2.6/144<1")
print("length reduction and signed quartic", checks)
# Sections 8--10.
for radius, kval in [(".05", ".712"), (".02", ".58")]:
    test("2*(.25+x+.00008)*(1+1.4*x)/(1-x)**2<k", x=Q(radius), k=Q(kval))
test(".712*9.001-2.999<3.43")
test("4*sqrt((3.43+.72*.05)*.00004)+1.6*.35*.0022<.05")
test("(3.43+.72*.05)*.00004/.42<.00034<.02**2")
test("1.4+.02*1.2<1.43")
test("1-.02*1.43>.97")
test(".58*9.001-2.999<2.25")
test("4*sqrt((2.25+.59*.05)*.00004)+1.6*.30*.00034<.04")
test("sqrt((2.25+.59*.05)*.00004)+.30*.00034/2<.01")
test("(2.25+.59*.04)/.97**2<2.42")
test(".23/.98>.234")
test(".27/1.02+.00008/.98<.266")
test("144-1.2*.00034>143.99")
test("(144+1.4*.00004)/144+.04/5+.01<1.019")
test(".04+sqrt(1.019*1.43**2*.00034/.97)<.08")
test("1.019/.97<1.06")
test("(143.99/288-.3*.04-.01)/1.03>.46")
test("143.99/144/1.03>.97")
test("15/16+sqrt(2.42*.00004*(143*.266**2-7.92))+.016*.516*sqrt(143*8.08)<1.24")
test("sqrt(.98/1.02)>.979")
test("4.04*sqrt(.00004)*2.42/.225<.28")
test("4*.266/.225*sqrt(2.42*.00004)<.047")
test(".032**2<4*.15*.002")
test(".047**2<4*.056*.01")
test(".336+.012*9.08<.46")
test(".012*144<1.8")
test("1.8*9.89-9>=8.802")
test("1.8*.46-.53/2>=.563")
test("3.6**2/(4*.75)<=4.32")
test("8.802-4.32*1.24-.04>3")
test(".563-.04>.5")
test(".5-4.32/16>0")
print("line moments and motion", checks)
print("passed")
