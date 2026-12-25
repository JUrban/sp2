"""Select the best trial per dimension that passes the radial checks."""
from decimal import Decimal, ROUND_CEILING
from concurrent.futures import ProcessPoolExecutor
from verify import HERE, ROWS, data, codes, angular, radial, ref, ctx, arb, json
import sys

def promote(n):
    dst = HERE/f"certificates/d{n}.json"
    k, previous, row = data(n)
    target = Decimal(row["upper"])
    if dst.exists():
        target = min(target, Decimal(json.loads(dst.read_text())["upper"]))
    ctx.prec = 192
    model = angular(n,k,previous)
    ctx.prec = 768
    for trial in sorted((HERE.parent/"scratch").glob(f"d{n}_*.json")):
        try:
            r = json.loads(trial.read_text())
            assert r["n"]==n
            den,count = radial(r, model, codes(n,False,r.get("extra",())))
            u = Decimal(str(float(den.mid())))
            u = u.quantize(Decimal(1).scaleb(u.adjusted()-13),rounding=ROUND_CEILING)
            if not den < arb(ref.rational(str(u))):
                u += Decimal(1).scaleb(u.adjusted()-13)
            assert 0 < den < arb(ref.rational(str(u)))
            if u<target:
                r["upper"]=str(u)
                dst.write_text(json.dumps(r,indent=2)+"\n")
                target=u
                print(n, 'radial pass', trial.name, u, count, flush=True)
        except Exception as e:
            print(n, 'reject', trial.name, repr(e)[:320],flush=True)
    if not dst.exists():
        print('MISSING',n,flush=True)
if __name__ == "__main__":
    with ProcessPoolExecutor(7) as workers:
        list(workers.map(promote,list(map(int,sys.argv[1:])) or list(ROWS)))
