"""Run one pair of independent line and angular comparisons."""

from pathlib import Path
import json
import sys

home = Path(__file__).resolve().parent
annulus = home.parents[1] / "solo16" / "annulus"
sys.path.insert(0, str(annulus / "paired"))


def table():
    r = json.loads((home / "lines.json").read_text())
    assert r["n"] == 16 and r["denom"] == 10**12
    data = r["rows"]
    assert len(data) == 97 and all(len(row) == 4 for row in data)
    assert all(type(a) is int for row in data for a in row)
    return data


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    rows = table()
    if sys.argv[1:] == ["--primary"]:
        import lines

        lines.data[:] = rows
        lines.main(first=188, mark=56000000)
        import angular as a

        a.rows[:] = rows
        a.ft.common()
        a.certify(*(a.evaluate(k, *a.ft.series(k)) for k in (1, 2)), first=188, limit=236)
    elif not sys.argv[1:]:
        import lines_cross as lc

        lc.table[:] = rows
        lc.main(first=188, mark=56000000000)
        import angular_cross as c

        c.rows[:] = rows
        indices = [c.F(i, c.step) for i in range(10 * c.step - 1, 16 * c.step + 2)]
        curves = [c.ft.curve(*triple, indices) for triple in c.ft.data()]
        c.check(curves, first=188, limit=236)
    else:
        raise ValueError("Use no arguments or --primary")


if __name__ == "__main__":
    main()
