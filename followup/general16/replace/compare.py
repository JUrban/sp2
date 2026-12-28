"""Read the printed coefficient rows in the source back into the verifier's format."""

from pathlib import Path
import re

if not __debug__:
    raise RuntimeError("Enable assertions")

root = Path(__file__).resolve().parent
t = (root / "replace.tex").read_text()
q = t.split(r"\label{p}", 1)[1].split(r"\end{equation}", 1)[0]
p = list(map(int, re.findall("[0-9]+", q)))


def rows(sect):
    for line in sect.splitlines():
        if re.fullmatch(r"[0-9]+(&-?[0-9]+)+\\\\", line):
            yield list(map(int, line[:-2].split("&")))


a, b = t.split(r"\label{outer}", 1)[1].split(r"\label{table}", 1)
coeff = [p] + list(rows(a))
assert coeff == [list(map(int, l.split())) for l in (root / "data.txt").read_text().splitlines()]
out = []
starts = {"B": 0, "V": 0}
for row in rows(b):
    tag = {5: "B", 8: "V"}[len(row)]
    out.append(" ".join(map(str, [tag, starts[tag], *row])))
    starts[tag] = row[0]
assert out == (root / "moments.txt").read_text().splitlines()
print(len(coeff), "lines of radial coefficients and", len(out), "projected bounds agree")
