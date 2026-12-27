"""Replay the numerical part of the four-distance paper and its prerequisites."""

import argparse
import json
from pathlib import Path
import re
import subprocess
import sys
import os

here = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--primary", action="store_true", help="also use the python-flint checkers")
parser.add_argument("--tables", action="store_true", help="compare typeset tables using pdftotext")
parser.add_argument("--search", action="store_true", help="try optional floating point searches")
args = parser.parse_args()
if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
    raise RuntimeError("Enable assertions for this replay.")


def integers(path):
    t = subprocess.check_output(["pdftotext", "-layout", path, "-"]).decode().replace("−", "-")
    return [
        s.split() for s in t.splitlines() if re.fullmatch(r" *[0-9]+(?: +(?:-?[0-9]+|·)){1,} *", s)
    ]


def data(path):
    return json.loads((here / (path + ".json")).read_text())


def matches(rows, numbers):
    assert [str(i) if i is not None else "·" for i in numbers] in rows, numbers


def tables():
    for path in ["../", "../short/"]:
        rows = integers(here / (path + ("annulus" if path == "../" else "short") + ".pdf"))
        d = data(path + "coefficients")
        for j in range(11):
            matches(
                rows, [j] + [d[k][j] for k in ("P_100000", "W_10000", "T_100000") if j < len(d[k])]
            )
    rows = integers(here / "../six/six.pdf")
    for j, p in enumerate(data("../six/table")):
        matches(rows, [j] + p)
    rows = integers(here / "twelve.pdf")
    caps = data("caps")
    for j in range(25):
        matches(rows, [j] + [caps[k][j] for k in ("6", "8", "10") if j < len(caps[k])])
    for p in data("flow"):
        matches(rows, p)
    print("All five printed coefficient tables match.", flush=True)


def run(name, compare=None):
    target = (here / (name + ".py")).resolve()
    print("Checking", name, flush=True)
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
    out = subprocess.check_output(
        [sys.executable, "-B", target.name], cwd=target.parent, env=env, text=True
    )
    if compare:
        assert json.loads(out.strip().splitlines()[-1]) == data(compare), name
    else:
        expected = target.with_suffix(".log")
        assert out == expected.read_text(), f"Output changed for {name}.\n{out}"


if __name__ == "__main__":
    if args.tables:
        tables()
    for name in (
        "../cross",
        "../short/cross",
        "../ten/check",
        "../six/cross",
        "contacts_cross",
        "caps_cross",
        "flow_cross",
        "fourier_cross",
    ):
        run(name)
    if args.primary:
        for name in (
            "../verify",
            "../short/verify",
            "../six/full",
            "../six/verify",
            "contacts",
            "caps",
            "flow",
            "fourier",
        ):
            run(name)
    if args.search:
        for name, compare in [
            ("../search", "../coefficients"),
            ("../short/search", "../short/coefficients"),
            ("../six/search", "../six/table"),
            ("find_caps", "caps"),
            ("find_flow", "flow"),
        ]:
            run(name, compare)
    print("All requested checks passed.")
