"""Combine independent radial and cyclic checks. Compare with the checked snapshot."""
import argparse
from hashlib import sha256
import json
from flint import fmpq as Q
from density import HERE, PRIOR, check, counts, decimal, dimensions, kernel, shell_data, witness
from shapes import geometry


def line(n):
    rec,digest = witness(n)
    upper = rec['upper' if n<49 else 'density_upper']
    assert decimal(upper)<decimal(PRIOR[n])
    geom_key = '-'
    if Q(rec['C']):
        source = kernel(n,rec)
        data = json.dumps(source,sort_keys=True).encode()
        geom_key = sha256(data).hexdigest()
        if n<49:
            X,F,m,split,blocks = shell_data(n,source)
            # An open count cutoff at a split would need a convention for both jumps.
            assert all(tau<X[split[0]] for tau,b,cost in counts(n,rec))
    return rec,digest,geom_key


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dims",type=int,nargs="*")
    parser.add_argument("--match",action="store_true",help="Compare file identities only")
    opt = parser.parse_args()
    dims = opt.dims or dimensions()
    if opt.match:
        saved = {}
        for row in (HERE/"audit.log").read_text().splitlines():
            n = int(row.split('D')[0])
            assert n not in saved
            saved[n] = [row.split()[2],*row.split()[-2:]]
        if not opt.dims:
            assert sorted(saved)==dims
    for n in dims:
        rec,digest,geom_key = line(n)
        if opt.match:
            upper = rec["upper" if n<49 else "density_upper"]
            assert saved[n]==[upper,digest,geom_key],n
            if n==51:
                result = (HERE/"power51.log").read_text().splitlines()[-1]
                assert result.startswith("51D power-profile PASS ") and result.split()[-1]==geom_key
            continue
        endpoint = check(n,rec)
        proof = geometry(n,rec)
        assert line(n)[1:]==(digest,geom_key),"Input changed during verification"
        print(endpoint,proof,digest,geom_key,flush=True)
    if opt.match:
        print(f"Matched {len(dims)} witness and kernel identities")


if __name__=="__main__":
    main()
