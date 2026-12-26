"""Look up a strict upper bound for the occupied fraction of an equal-ball packing."""
from argparse import ArgumentParser
import csv
from functools import lru_cache
from pathlib import Path
import sys
from flint import arb as R, ctx

if not __debug__:
    raise RuntimeError("Enable assertions")
HERE = Path(__file__).resolve().parent
LIMIT = 65536
INTERVALS = HERE / "lead/continuation/coefficients.csv"
# Gain over log2(2*pi/e)/2, units 10^(-12). See a55/wide/laplace/contour.md.
CONTOUR = [(56,54980),(60,147869),(80,500140),(100,729815),(150,1065902),
           (200,1260106),(300,1474705),(400,1595972),(500,1676447),
           (800,1811015),(1000,1875395),(2000,1992049),(4000,2065209),
           (10000,2120748),(20000,2141938),(40000,2148853),
           (100000,2153314),(200000,2154429)]


@lru_cache(maxsize=1)
def individual():
    with (HERE/"results.csv").open() as f:
        return {int(row["dimension"]):(row["density_strict_upper"],row["proof"])
                for row in csv.DictReader(f)}


@lru_cache(maxsize=1)
def blocks():
    with INTERVALS.open() as f:
        return [(int(row["start"]),int(row["stop_inclusive"]),row["upper_coefficient"])
                for row in csv.DictReader(f)]


@lru_cache(maxsize=1)
def scaled():
    path=str(HERE/"a57")
    sys.path.insert(0,path)
    old=ctx.prec
    try:
        from uniform import table,samples
        return [(s[0],*row) for s,row in zip(samples,table,strict=True)]
    finally:
        ctx.prec=old
        sys.path.remove(path)


def analytic(n):
    """Yield (upper bound for log density, proof) pairs. Logs are natural."""
    assert n>LIMIT
    gamma=((2*R.pi()).log()-1)/2
    ln2=R(2).log()
    root=R(n).root(3)
    if n<10**8:
        l,r,c=next(row for row in blocks() if row[1]>=n)
        assert l<=n<=r
        yield -gamma*n+R(c)*root, f"lead/continuation/README.md [{l},{r}]"
    for m,h,c,b,d in scaled():
        if m<=n:
            yield -R(h)*n*ln2+R(c)*root+R(b)+R(d)*(R(n)/m).log(),f"a57/uniform.md [{m},infinity)"
    if n>=4*10**9:
        gain,path=8867,"disc/README.md"
        if n>=5*10**9:
            gain,path=24386,"laplace/signed.md"
        for k,g in CONTOUR:
            if k*10**8<=n:
                gain,path=g,"laplace/contour.md"
        yield -(gamma+ln2*gain/10**12)*n,"a55/wide/"+path
    if n>=2*10**12:
        b=R("1.114528823468")*R.pi()*R(".3124226")/(2*(R.pi()*R("2.135625")).cosh()**2)
        tau=n*b*b/2
        overhead=(R("3.35")+tau.log()/2)/tau
        if n>=10**16:
            loss=R(".816")*b.sqrt()+10*(R(".84")*b+overhead)
            proof="near.md"
        elif n>=10**15:
            loss=R("1.85")*b.sqrt()+28*b+overhead
            proof="threshold.md"
        else:
            loss=R("3.65")*b.sqrt()+112*b+overhead
            proof="README.md"
        yield -(gamma+b*(1-loss)/2)*n,"lead/adaptive/"+proof


def scientific(bound):
    """Round e**bound upward, keeping the exponent separate from the mantissa."""
    log10=R(10).log()
    y=bound/log10
    k=int(y.upper().floor().unique_fmpz())
    m=int(((y-k+12)*log10).exp().upper().ceil().unique_fmpz())+1
    assert R(m).log()+(k-12)*log10 > bound
    return f"{str(m)[0]}.{str(m)[1:]}e{k+len(str(m))-13}"


def density(n):
    if n<5 or n in (8,24):
        raise ValueError(f"{n} is outside this table. Use n >= 5 except 8 and 24.")
    if n<=LIMIT:
        return individual()[n]
    with ctx.workprec(220+n.bit_length()):
        value,ref=min(analytic(n),key=lambda p:p[0].upper())
        return scientific(value),ref


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("dimensions",type=int,nargs="+")
    args=parser.parse_args()
    writer=csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow(["dimension","density_strict_upper","proof"])
    for n in args.dimensions:
        try:
            writer.writerow([n,*density(n)])
        except ValueError as exc:
            parser.error(str(exc))


if __name__=="__main__":
    main()
