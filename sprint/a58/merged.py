"""Audit the link from each a36 certificate to the sprint's current selected decimals."""
from csv import DictReader
from decimal import Decimal
from fractions import Fraction
from argparse import ArgumentParser

from high_inventory import ranges
from inventory import A36, HERE, read
from replay_high import HIGH, key, verified


def add_rows(source, report, data):
    covered = verified(report)
    with source.open() as stream:
        for row in DictReader(stream):
            digest = key(row)
            if digest not in covered:
                continue
            start,end = covered.pop(digest)
            assert int(row["dimension"]) == start
            uppers = row["upper"].split()
            assert len(uppers) == start-end+1
            for i, upper in enumerate(uppers):
                if start-i in data:
                    assert data[start-i] == upper
                data[start-i] = upper
    assert not covered


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--require-all", action="store_true")
    options = parser.parse_args()
    data = read(A36 / "modal.csv",279,1350,"modal.log")
    data.update(read(A36 / "batches.csv",1351,4096,"batches.log"))
    add_rows(HIGH / "certificates.csv",HERE / "contracted.log",data)
    add_rows(HERE / "sample12288.csv",HERE / "sixth-sample.log",data)
    chosen,improvable,remaining,seen = set(),set(),set(),set()
    with (HERE.parent/"results.csv").open() as stream:
        for record in DictReader(stream):
            n = int(record["dimension"])
            assert n not in seen
            seen.add(n)
            value = record["density_strict_upper"]
            origin = record["witness"]
            if origin.startswith("a36/"):
                if n not in data:
                    remaining.add(n)
                    continue
                assert value == data[n] and n not in chosen
                proof = "a36/README.md" if n <= 4096 else "a36/high/README.md"
                assert record["proof"] == proof
                if n <= 1350:
                    assert origin == "a36/modal.csv"
                elif n <= 4096:
                    assert origin == "a36/batches.csv"
                else:
                    assert origin == "a36/high/certificates.csv"
                if record["baseline_59c8f90"]:
                    ratio = Fraction(record["baseline_59c8f90"])/Fraction(value)
                    assert 1 < Fraction(record["improvement_factor_floor"]) <= ratio
                chosen.add(n)
            elif n in data and Decimal(data[n]) < Decimal(value):
                improvable.add(n)
    print("Selected a36 decimals and sources match on",len(chosen),"rows",list(ranges(chosen)))
    print("Additional verified candidates below current table",list(ranges(improvable)))
    print("Selected a36 rows outside the independent replay",list(ranges(remaining)))
    if options.require_all:
        assert data.keys() <= seen and not remaining and not improvable


if __name__ == "__main__":
    main()
