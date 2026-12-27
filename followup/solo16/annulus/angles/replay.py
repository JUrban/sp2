"""Run the numerical checks for A range of angles in dimension sixteen."""

import argparse
from pathlib import Path
import subprocess
import sys
import os

here = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--primary", action="store_true", help="also run python-flint checks")
parser.add_argument("--earlier", action="store_true", help="include prerequisite papers")
parser.add_argument(
    "--tables", action="store_true", help="compare printed tables or hashes using pdftotext"
)
parser.add_argument(
    "--search", action="store_true", help="retry numerical searches in a temporary directory"
)
args = parser.parse_args()
if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
    raise RuntimeError("Enable assertions for this replay.")
env = dict(
    os.environ,
    OPENBLAS_NUM_THREADS="1",
    MKL_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
    BLIS_NUM_THREADS="1",
)


def run(name, folder=here):
    print("Checking", name, flush=True)
    return subprocess.check_output(
        [sys.executable, "-B", here / (name + ".py")], cwd=folder, env=env, text=True
    )


def main():
    if args.earlier:
        subprocess.run(
            [sys.executable, "-B", "replay.py", *sys.argv[1:]],
            cwd=here.parent / "segments",
            env=env,
            check=True,
        )
    for name in ["crosscheck", "check"] if args.primary else ["crosscheck"]:
        contents = run(name)
        assert contents == (here / (name + ".log")).read_text(), contents
    print("All requested angle checks passed.")


if __name__ == "__main__":
    main()
