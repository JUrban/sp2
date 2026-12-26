"""Cross-check a36 decimal endpoints and the input files used in the replay logs."""
import csv
from decimal import Decimal
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
A36 = HERE.parent / "a36"

if not __debug__:
    raise RuntimeError("Enable assertions")


def read(path, first, last, report=None, field="upper"):
    if report:
        log = (HERE / report).read_text().splitlines()
        assert log[0] == f"{path.name} {sha256(path.read_bytes()).hexdigest()}"
        assert log[-1].startswith("PASS ")
        if report == "batches.log":
            data = (A36 / "coefficients.py").read_bytes()
            assert log[1] == f"coefficients.py {sha256(data).hexdigest()}"
    table = {}
    with path.open() as f:
        for record in csv.DictReader(f):
            top = int(record["dimension"])
            for i, value in enumerate(record[field].split()):
                n = top-i
                assert n not in table and 0 < Decimal(value) < 1
                table[n] = value
    assert set(table) == set(range(first, last+1))
    return table


def better(new, old, source, factor, lo):
    overlap = {n for n in new if n >= lo and n in old}
    limit = Fraction(factor)
    assert overlap and min(overlap) == lo
    assert all(Fraction(new[n]) < limit*Fraction(old[n]) for n in overlap)
    print("PASS", source, len(overlap), "ratios below", factor, "on", lo, "through", max(overlap))


def main():
    singles = read(A36 / "modal.csv", 279, 1350, "modal.log")
    groups = read(A36 / "batches.csv", 1351, 4096, "batches.log")
    pilots = read(A36 / "certificates.csv", 3600, 4096, "pilot.log")
    direct = singles | groups
    assert read(A36 / "bounds.csv", 279, 4096) == direct
    print("PASS", len(direct), "printed decimals reproduced exactly")
    a06 = read(HERE.parent / "a06" / "certificates.csv", 97, 4096)
    for lo, ratio in [(279, ".991"), (500, ".877"), (2000, ".471"), (3000, ".184"), (4000, ".045")]:
        better(direct, a06, "a06", ratio, lo)
    lead = read(HERE.parent / "lead" / "paths" / "results.csv", 2000, 65536)
    better(direct, lead, "lead/paths", ".415", 2000)
    better(direct, pilots, "a36 pilot", ".652", 3600)
    # The published comparison cites a specific version of a35.
    a35 = HERE.parent / "a35" / "results.csv"
    pinned = "beee16e79a09be02e0ce65653f24fe9822fee750228519630ccb455bb72f4fbf"
    if a35.exists() and sha256(a35.read_bytes()).hexdigest() == pinned:
        better(direct, read(a35, 3000, 65536), "a35 at 00d89dd", ".704", 3000)
    a18 = read(HERE.parent / "a18" / "results.csv", 49, 279, field="density_upper")
    assert Decimal(a18[279]) < Decimal(direct[279])
    print("PASS", "a18 is smaller at 279")


if __name__ == "__main__":
    main()
