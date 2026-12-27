"""Check both the LaTeX source and PDF appendix against the exact arithmetic inputs."""

from pathlib import Path
import json, re, subprocess

here = Path(__file__).resolve().parent


def read(n):
    return json.loads((here.parent / (n + ".json")).read_text())


def lists():
    for key in ("n", "r", "z"):
        doc = read("rounding/" + key)
        if (doc["scale"], doc["taper"], doc["tail"], doc["tau"]) != (10**14, 1, 2, "29/100"):
            raise ValueError("metadata", key)
        yield "price", [doc["price"]]
        yield "b", doc["b"]
        yield "z", doc["z"]
        for j, g in enumerate(doc["G"]):
            if g != [list(row) for row in zip(*g)]:
                raise ValueError("asymmetric", key, j)
            yield (
                ("M" + str(j) if j else "G0"),
                [c for i, row in enumerate(g) for c in row[: i + 1]],
            )
    doc = read("rounding/shift")
    if doc["scale"] != 10**11:
        raise ValueError("shift scale")
    for key in "fg":
        yield "shift " + key, doc[key]
    for key in ["index2", "index3"]:
        yield key, read("characters/" + key)
    if read("even")["s"] != 3:
        raise ValueError("even scale")
    yield "even", read("even")["z"]


def check(t, which):
    groups = list(lists())
    labels = {k for k, _ in groups}
    lines = t.replace("−", "-").splitlines()
    i = 0
    z = 0
    while i < len(lines):
        tag = lines[i].strip()
        i += 1
        if tag not in labels:
            continue
        if not groups or groups[0][0] != tag:
            raise ValueError("unexpected label", tag)
        name, vs = groups.pop(0)
        a = []
        while i < len(lines) and re.fullmatch(r"\s*-?\d+(?:\s+-?\d+)*\s*", lines[i]):
            a.extend(map(int, lines[i].split()))
            i += 1
        if a != vs:
            raise ValueError("unexpected data", tag, len(a), len(vs))
        z += len(a)
    if groups:
        raise ValueError("remaining groups", len(groups))
    print(which, z, "integers match")


if __name__ == "__main__":
    check((here / "lattice.tex").read_text().split(r"\appendix")[-1], "Source")
    txt = subprocess.check_output(
        ["pdftotext", "-layout", str(here / "lattice.pdf"), "-"], text=True
    )
    check(txt[txt.index("Record n for Lemma") :], "PDF")
