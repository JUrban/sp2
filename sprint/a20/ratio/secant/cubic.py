"""One real saddle parameter illustrating the signed derivative estimate."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from params import A, alpha, ball, p, roots, secant

assert secant, "Use --secant"
x = A(".021")
r = ball(p)/(1-x)
terms = [((r-ball(p))/(r-z),v) for z,v in roots]
beta = x*x+2*alpha-2*sum(v*(h*h).real for h,v in terms)
W = 2*x**3+4*alpha+4*sum(abs(v)*abs(h)**3 for h,v in terms)
C = 2*x**3+4*alpha-4*sum(v*(h*h*h).real for h,v in terms)
F = 6*x**4+12*alpha+12*sum(abs(v)*abs(h)**4 for h,v in terms)
limit = 5000*beta*beta.sqrt()
signed = abs(C)+A(".026")*F
assert 2*W > A(".0109") > A(".0015") > limit > A(".0014")
assert 105*beta>limit and signed < A(".000085")
print("2W", 2*W, "limit", limit, "signed bound", signed)
