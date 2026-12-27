"""Check both the LaTeX source and PDF appendix against the exact arithmetic inputs."""

from pathlib import Path
import json, re, subprocess

here = Path(__file__).resolve().parent


def read(n):
    return json.loads((here / (n + ".json")).read_text())


def lists():
    d = read("cyclic")
    if (d["scale"], d["taper"], d["tail"], d["tau"]) != (10**14, 1, 2, "29/100"):
        raise ValueError("metadata")
    yield "price", [d["price"]]
    for k in ("b", "z"):
        yield k, d[k]
    for j, g in enumerate(d["G"]):
        if g != [list(row) for row in zip(*g)]:
            raise ValueError("asymmetric")
        yield ("M" + str(j) if j else "G0"), [v for i, row in enumerate(g) for v in row[: i + 1]]
    s = read("far")
    if s["scale"] != 10**5:
        raise ValueError("shift scale")
    yield "shift", s["z"]
    yield "roots", read("roots")


def appendix():
    for k, c in lists():
        print(k)
        width = max(len(str(v)) for v in c)
        n = 94 // (width + 1)
        for i in range(0, len(c), n):
            print(" ".join(str(a).rjust(width) for a in c[i : i + n]))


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
    check((here / "single.tex").read_text().split(r"\appendix")[-1], "Source")
    txt = subprocess.check_output(
        ["pdftotext", "-layout", str(here / "single.pdf"), "-"], text=True
    )
    check(txt[txt.index("Integer coefficients") :], "PDF")
