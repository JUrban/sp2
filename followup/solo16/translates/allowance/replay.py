"""Replay and compare the two sign checks, optionally repeat numerical rounding."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import json
import os
import subprocess
import sys
import tempfile

here = Path(__file__).resolve().parent
env = dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
env.pop("BUMP", None)


def run(file, *args):
    return subprocess.check_output(
        [sys.executable, "-B", here / file, *args], env=env, text=True, cwd=here
    )


def cleaned(s):
    return [l.rstrip() for l in s.splitlines() if not l.startswith("Progress ")]


def replay(f, opts):
    doc = json.loads(f.read_text())
    stem = f.stem
    print(
        stem,
        sha256(f.read_bytes()).hexdigest(),
        "beta",
        doc["beta"],
        "upper",
        doc["claim"],
        flush=True,
    )
    primary = cleaned(f.with_suffix(".log").read_text())
    other = cleaned(f.with_suffix(".cross.log").read_text())
    if not (primary[-1] == "All checks passed." and other[-1] == "PASS"):
        raise ValueError("uncompleted record")
    if primary[0].split()[-1] != doc["claim"]:
        raise ValueError("bound")
    if not (
        Fraction(primary[1].split()[-1]) == Fraction(other[0].split()[-1]) < Fraction(doc["claim"])
    ):
        raise ValueError("ratio")
    fit = here.parent / "search" / stem
    if opts.round:
        if stem == "ap815" and not fit.with_suffix(".npz").exists():
            print("  no numerical state for this intermediate iterate")
        else:
            with tempfile.TemporaryDirectory() as d:
                out = Path(d) / f.name
                run("export.py", fit, out)
                if out.read_bytes() != f.read_bytes():
                    raise ValueError("rounding")
            print("  rounded byte for byte", flush=True)
    if opts.records_only:
        return
    for script, expected in [("check_charge.py", primary), ("verify_charge.py", other)]:
        if script == "verify_charge.py" and opts.primary:
            continue
        print("  checking", script, flush=True)
        result = cleaned(run(script, f))
        if result != expected:
            print("\n".join(result))
            raise ValueError(f"{script} output differs from saved record")
        print(" ", result[-1], flush=True)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("names", nargs="*", help="certificate stems, e.g. ap100r")
    parser.add_argument("--all", action="store_true", help="include every intermediate certificate")
    parser.add_argument(
        "--round", action="store_true", help="also regenerate JSON from saved numerical fits"
    )
    limit = parser.add_mutually_exclusive_group()
    limit.add_argument("--primary", action="store_true", help="only the faster sign check")
    limit.add_argument(
        "--records-only",
        action="store_true",
        help="compare log summaries without rerunning the sign checks",
    )
    opts = parser.parse_args()
    if opts.all and opts.names:
        parser.error("--all does not take certificate names")
    if opts.all:
        selected = sorted(here.glob("ap*.json"))
    else:
        selected = [
            here / (Path(name).stem + ".json") for name in opts.names or ["ap80865", "ap100h"]
        ]
    if not selected:
        raise ValueError("no certificates")
    for f in selected:
        replay(f, opts)


if __name__ == "__main__":
    main()
