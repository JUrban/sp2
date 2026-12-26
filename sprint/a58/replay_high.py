"""Incremental replay and reconciliation of contracted certificates."""
import argparse
from csv import DictReader
from hashlib import sha256
from pathlib import Path
from time import process_time

from higher import HIGH, certify, formulas

if not __debug__:
    raise RuntimeError("Enable assertions")


def key(row):
    # Include the exact input data consumed by the scalar witness builder.
    matrix = formulas()[row["formula"]]
    return sha256(repr((sorted(row.items()),matrix)).encode("ascii")).hexdigest()


def verified(path):
    if not path.exists():
        return {}
    out = {}
    for line in path.read_text().splitlines():
        passed, first, last, digest, seconds = line.split()
        assert passed == "PASS" and digest not in out
        out[digest] = (int(first), int(last))
    return out


def run(files, report, reconcile):
    previous = verified(report)
    count, seen = 0, set()
    for path in files:
        with path.open() as stream:
            rows = list(DictReader(stream))
        for row in rows:
            digest = key(row)
            n = int(row["dimension"])
            dims = list(range(n,n-len(row["upper"].split()),-1))
            assert not seen.intersection(dims)
            if digest not in previous:
                assert not reconcile, ("Missing receipt", n)
                start = process_time()
                assert certify(row) == dims
                with report.open("a") as log:
                    print("PASS",dims[0],dims[-1],digest,round(process_time()-start,1),file=log)
                print("PASS",dims[0],dims[-1],flush=True)
            else:
                assert previous[digest] == (dims[0],dims[-1])
            count += 1
            seen.update(dims)
    if seen:
        print("Verified",count,"rows,",len(seen),"dimensions",min(seen),"through",max(seen),
              "gaps",max(seen)-min(seen)+1-len(seen))
    if reconcile:
        assert seen and len(previous) == count


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sources",nargs="*",default=["certificates.csv"])
    parser.add_argument("--log",type=Path,required=True)
    parser.add_argument("--reconcile",action="store_true")
    args = parser.parse_args()
    run([HIGH/name for name in args.sources], args.log, args.reconcile)
