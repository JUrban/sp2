"""Run the numerical checks for Contact segments in dimension sixteen."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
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
            cwd=here.parent / "paired",
            env=env,
            check=True,
        )
    if args.tables:
        text = subprocess.check_output(
            ["pdftotext", "-layout", here / "segments.pdf", "-"]
        ).decode()
        for name in ("caps", "joint", "third"):
            digest = hashlib.sha256((here / (name + ".json")).read_bytes()).hexdigest()
            assert any(name + ".json" in row and digest in row for row in text.splitlines())
        print("All three hashes match the paper.", flush=True)
    for suffix in ["_cross", ""] if args.primary else ["_cross"]:
        for test in ("local", "ends", "charges"):
            name = test + suffix
            contents = run(name)
            assert contents == (here / (name + ".log")).read_text(), contents
    if args.search:
        with tempfile.TemporaryDirectory() as d:
            for name in ("caps", "joint", "third"):
                log = run("find_" + name, d)
                path = name + ".json"
                val = json.loads(log.strip().splitlines()[-1])
                assert val == json.loads((here / path).read_text()), name
        print("Searches reproduced all three inputs.")
    print("All requested contact-segment checks passed.")


if __name__ == "__main__":
    main()
