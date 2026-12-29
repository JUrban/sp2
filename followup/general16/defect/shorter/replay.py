"""Reproduce the two ordered contact tests and the shorter distance bound."""

import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import sys

here = Path(__file__).resolve().parent
ordered = here.parent / "order"
partners = here.parents[2] / "solo16/annulus/partners"


def run(args):
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
        raise RuntimeError("Enable assertions for the replay.")
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    env.pop("PYTHONPATH", None)
    if args.earlier:
        subprocess.run(
            [
                sys.executable,
                "-B",
                "replay.py",
                "--earlier",
                *[s for s in ("--primary", "--tables") if getattr(args, s[2:])],
            ],
            cwd=partners,
            env=env,
            check=True,
        )
    if args.tables:
        text = subprocess.check_output(
            ["pdftotext", "-layout", "shorter.pdf", "-"], cwd=here
        ).decode()
        for f in ["planes.json", "kernels.json"]:
            assert hashlib.sha256((here / f).read_bytes()).hexdigest() in text
        print("Both input digests match the paper", flush=True)
    jobs = [
        (ordered, "slices", "slices", []),
        (here, "plane", "plane_cross", []),
        (here, "cross_rows", "cross_rows", []),
    ]
    if args.primary:
        jobs.extend(
            [
                (ordered, "caps", "caps", []),
                (here, "plane", "plane", ["--primary"]),
                (here, "test_rows", "rows", []),
            ]
        )
    for folder, name, stem, opts in jobs:
        print("Checking", stem, flush=True)
        s = subprocess.check_output(
            [sys.executable, "-B", name + ".py", *opts], cwd=folder, env=env
        )
        if s != (folder / (stem + ".log")).read_bytes():
            raise ValueError(f"{stem} log mismatch\n{s.decode()}")
    print("All requested shorter distance checks passed", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--primary", action="store_true", help="also run python-flint and polar checks")
    p.add_argument(
        "--tables", action="store_true", help="compare file digests with the paper using pdftotext"
    )
    p.add_argument(
        "--earlier", action="store_true", help="include the previous papers via the partners replay"
    )
    run(p.parse_args())
