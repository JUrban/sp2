"""Cross-check a36 decimal endpoints and the input files used in the replay logs."""
import csv
from decimal import Decimal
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


def better(new, old, source):
    overlap = set(new) & set(old)
    assert overlap and all(Decimal(new[n]) < Decimal(old[n]) for n in overlap)
    print("PASS", source, len(overlap), "strict improvements on", min(overlap), "through", max(overlap))


def main():
    singles = read(A36 / "modal.csv", 279, 1350, "modal.log")
    groups = read(A36 / "batches.csv", 1351, 4096, "batches.log")
    pilots = read(A36 / "certificates.csv", 3600, 4096, "pilot.log")
    direct = singles | groups
    assert read(A36 / "bounds.csv", 279, 4096) == direct
    print("PASS", len(direct), "printed decimals reproduced exactly")
    better(direct, read(HERE.parent / "a06" / "certificates.csv", 97, 4096), "a06")
    better(direct, read(HERE.parent / "lead" / "paths" / "results.csv", 2000, 65536), "lead/paths")
    better(direct, pilots, "a36 pilot")
    a18 = read(HERE.parent / "a18" / "results.csv", 49, 279, field="density_upper")
    assert Decimal(a18[279]) < Decimal(direct[279])
    print("PASS", "a18 is smaller at 279")


if __name__ == "__main__":
    main()
