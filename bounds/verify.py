"""Rigorous check of the amplitudes, angular blocks, radial functions and endpoints.

Run without -O. The exploratory solver is neither imported nor trusted.
"""
from inputs import HERE, ROWS, data, codes, ref
from flint import fmpq as Q, ctx, arb
from concurrent.futures import ProcessPoolExecutor
import argparse, json

if not __debug__:
    raise RuntimeError("Proof requires assertions")

def angular(n, k, previous):
    assert k["dimension"] == n
    c, X, Y = (list(map(Q, k[s])) for s in ("gegenbauer","knots","phi"))
    assert len(c) >= 2 and len(X) >= 2
    P = ref.base.angular(n, c)
    inner = ref.base.triangles(P, X, Y)
    if "long" in previous:
        j = previous["split"]
        mixed, ab = ref.independent(n, c, P, X, Y, j, previous)
    elif "split" in k:
        j = k["split"]
        w, t = list(map(Q, k["w"])), Q(k["k"])
        L = ref.two.cross(n, c, w, t)
        mixed = ref.two.mixed(P, L, X, Y, j, t)
        ab = (w[0], t*t)
    else:
        j, ab, mixed = len(X), (1,1), 0
    return X, Y, j, ab, sum(c), inner+mixed

def radial(r, model, constraints):
    n = r["n"]
    X,Y,j,outer,B,_ = model
    assert len(r["costs"]) == len(constraints)
    paid = [(t,m,Q(cost)) for (t,m), cost in zip(constraints,r["costs"])]
    assert all(1<t<1+X[-1] and m>0 and cost>=0 for t,m,cost in paid)
    assert all(a[0]<b[0] for a,b in zip(paid,paid[1:]))
    amp,s,C = (Q(r[key]) for key in ("amplitude","s0","C"))
    assert min(amp,s,C)>0 and len(r["laguerre"]) >= 2
    P,H = ref.base.polynomials(n, list(map(Q,r["laguerre"])))
    assert P(0)>0 and H(0)>0
    ref.base.ray(H, Q(0))
    ref.base.ray(-P, s*(1+X[-1]))
    checks = 0
    for i,(l,u,intercept,slope) in enumerate(ref.base.segments(X,Y)):
        a,b = (1,1) if i<j else outer
        for lo,hi,cost in ref.proof.intervals(1+l,1+u,paid):
            def allowance(v):
                g = amp*(-intercept-slope*(v-1)).exp()
                return ((2*a-b*g)*g/B + arb(cost/C), -2*slope*g*(a-b*g)/B)
            checks += ref.base.pair(P,s,C,allowance,lo,hi)
    total = P(0)+C+sum(D for _,_,D in paid)
    den = arb(total/H(0))*(arb(s)/8)**(arb(n)/2)/(1+arb(n)/2).gamma()
    return den, checks

def replay_one(n):
    k,previous,row = data(n)
    ctx.prec = 192
    model = angular(n, k, previous)
    ctx.prec = 768
    r = json.loads((HERE/f"certificates/d{n}.json").read_text())
    assert r["n"] == n
    constraints = codes(n, True, r.get("extra",()))
    den,checks = radial(r,model,constraints)
    assert 0<den<arb(ref.rational(r["upper"])) and ref.rational(r["upper"])<ref.rational(row["upper"])
    return f"{n:2}D PASS < {r['upper']}  triangle boxes {model[-1]}  pair intervals {checks}  two rays"

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("dims",type=int,nargs="*")
    p.add_argument("--jobs",type=int,default=1)
    args = p.parse_args()
    dims = args.dims or sorted(ROWS)
    assert set(dims)<=set(ROWS)
    if 9 in dims:
        print("9D invokes the published de Laat et al. average count of 373.")
    with ProcessPoolExecutor(args.jobs) as pool:
        for report in pool.map(replay_one,dims):
            print(report,flush=True)
    print("PASS",len(dims),"strict unrestricted density bounds")
