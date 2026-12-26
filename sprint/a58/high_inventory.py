"""Match the independent contraction log to the final a36 table, checking exact decimals."""
from csv import DictReader
from fractions import Fraction
from itertools import groupby
from pathlib import Path
from sys import argv

from replay_high import HIGH, key, verified
from inventory import read

if not __debug__:
    raise RuntimeError("Enable assertions")


def ranges(keys):
    for _, group in groupby(enumerate(sorted(keys)),lambda pair: pair[1]-pair[0]):
        block = [value for _,value in group]
        yield block[0],block[-1]


def main():
    report = verified(Path(__file__).with_name("high.log"))
    with (HIGH / "certificates.csv").open() as f:
        rows = list(DictReader(f))
    full = {}
    seen = set()
    for row in rows:
        digest = key(row)
        top = int(row["dimension"])
        uppers = row["upper"].split()
        if digest in report:
            assert report.pop(digest) == (top,top-len(uppers)+1)
            seen.update(range(top-len(uppers)+1,top+1))
        for i,value in enumerate(uppers):
            assert top-i not in full
            full[top-i] = value
    assert not report and seen
    assert full == read(HIGH / "bounds.csv",4097,max(full))
    print("Serialized bounds match",len(full),"decimal endpoints on",list(ranges(full)))
    old = read(HIGH.parents[1] / "a35" / "results.csv",3000,65536)
    assert all(0 < Fraction(full[n]) < Fraction(old[n]) for n in full)
    print("PASS strict decimal improvements on all",len(full),"vs a35")
    print("Independent scalar replay",len(seen),"on",list(ranges(seen)))
    if "--require-all" in argv:
        assert set(full) == seen


if __name__ == "__main__":
    main()
