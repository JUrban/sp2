"""Optimize the amplitude of all nonorigin features. Only verify.py certifies."""
from inputs import HERE, ROWS, data, codes
from fractions import Fraction as F
import math, json, time, sys
import numpy as np
from nested_counts_37_20261225.search import solve, floats

def fit(n, amp=1., degree=None, margin=None, scale=1., extra=()):
    k, r, row = data(n)
    degree = degree or len(r["laguerre"]) - 1
    margin = margin or float(row["margin"])
    X, Y, c = [floats(k[key]) for key in ("knots", "phi", "gegenbauer")]
    s = float(F(k["s0"])) * scale
    cut = X[r.get("split",k.get("split",-1))]
    a = float(F(k.get("w",[1])[0]))
    b = float(F(k.get("k",1)))**2
    if "long" in r:
        a = float(F(r["between"][0]))
        b = sum(floats(r["long"]))/sum(c)
    def cap(v):
        h = amp*np.exp(-np.interp(v-1, X, Y))
        factor = np.where(v-1 > cut + 1e-10, 2*a-b*h, 2-h)
        return np.where(v-1 >= X[-1]-1e-10, 0, h*factor/sum(c))
    counts = codes(n, False, extra)
    z = solve(n, s, cap, X, [float(t) for t,_ in counts], [m for _,m in counts], d=degree, margin=margin)
    est = sum(z) * (s/8)**(n/2)/math.gamma(1+n/2) / sum(z[i]*(-1)**i for i in range(degree+1))
    terms = [str(F(x)) for x in z]
    return dict(n=n,amplitude=str(F(amp)),s0=str(F(s)),C=terms[degree+1],laguerre=terms[:degree+1],costs=terms[degree+2:],margin=margin,extra=extra), est

def run(n, amp, degree=None, margin=None, scale=1., extra=()):
    t = time.time()
    try:
        result, est = fit(n, amp, degree, margin, scale, extra)
        delta = (1-est/float(ROWS[n]["upper"]))*1e6
        print(n, amp, degree, margin, scale, est, 'ppm', round(delta,6), 'sec', round(time.time()-t,2), flush=True)
        if delta>0:
            dst = HERE.parent / f"scratch/d{n}_{amp}_{degree}_{margin}_{scale}_extra{len(extra)}.json"
            dst.write_text(json.dumps(result, indent=2)+'\n')
        return delta
    except Exception as e:
        print(n, amp, degree, margin, scale, repr(e), flush=True)
        return -1e20

if __name__ == "__main__":
    for val in sys.argv[2:]:
        run(int(sys.argv[1]),float(val))
