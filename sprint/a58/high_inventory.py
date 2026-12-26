"""Match the independent contraction log to the final a36 table, checking exact decimals."""
from csv import DictReader
from fractions import Fraction
from itertools import groupby
from pathlib import Path
from argparse import ArgumentParser

from replay_high import HIGH, key, verified
from inventory import read

if not __debug__:
    raise RuntimeError("Enable assertions")


def ranges(keys):
    for _, group in groupby(enumerate(sorted(keys)),lambda pair: pair[1]-pair[0]):
        block = [value for _,value in group]
        yield block[0],block[-1]


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--log", type=Path, default=Path(__file__).with_name("contracted.log"))
    parser.add_argument("--from-staging", type=Path, help="filter the specified larger log into --log")
    parser.add_argument("--require-all", action="store_true")
    options = parser.parse_args()
    receipts = options.log
    with (HIGH / "certificates.csv").open() as f:
        rows = list(DictReader(f))
    if options.from_staging is not None:
        receipts_by_key = {}
        assert options.from_staging.resolve() != receipts.resolve()
        for line in options.from_staging.read_text().splitlines():
            receipts_by_key[line.split()[3]] = line
        if options.require_all:
            assert set(map(key,rows)) <= set(receipts_by_key)
        receipts.write_text("".join(receipts_by_key[key(row)] + "\n" for row in rows
                                    if key(row) in receipts_by_key))
    report = verified(receipts)
    full = {}
    seen = set()
    witnesses = shifts = direct = 0
    for row in rows:
        digest = key(row)
        top = int(row["dimension"])
        uppers = row["upper"].split()
        if digest in report:
            assert report.pop(digest) == (top,top-len(uppers)+1)
            seen.update(range(top-len(uppers)+1,top+1))
            applications = (len(uppers)-1)//int(row["stride"])
            witnesses += 1
            shifts += applications
            direct += 1 + (applications > 0)
        for i,value in enumerate(uppers):
            assert top-i not in full
            full[top-i] = value
    assert not report and seen
    assert full == read(HIGH / "bounds.csv",4097,max(full))
    print("Serialized bounds match",len(full),"decimal endpoints on",list(ranges(full)))
    old = read(HIGH.parents[1] / "a35" / "results.csv",3000,65536)
    ratios = {n: Fraction(value)/Fraction(old[n]) for n,value in full.items()}
    assert all(0 < x < 1 for x in ratios.values())
    print("PASS strict decimal improvements on all",len(full),"vs a35")
    worst, where = max((x,n) for n,x in ratios.items())
    units,part = divmod(worst.numerator*1000000//worst.denominator+1, 1000000)
    print("Worst ratio vs a35 at",where,"strictly below",f"{units}.{part:06d}")
    scale = 10**12
    total = sum(scale*x.numerator//x.denominator for x in ratios.values())
    low = total//len(ratios)
    assert (low+2) < scale
    print("Mean ratio lies in",f"[0.{low:012d}, 0.{low+2:012d})")
    print("Independent scalar replay",len(seen),"on",list(ranges(seen)))
    print(witnesses,"witnesses,",shifts,"contractions,",direct,"direct full projections")
    if options.require_all:
        assert set(full) == seen


if __name__ == "__main__":
    main()
