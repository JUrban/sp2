"""Run the numerical checks for Weighted exceptions in dimension sixteen."""

import argparse
import tempfile, hashlib, json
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
    path = here / (name + ".py")
    print("Checking", name, flush=True)
    return subprocess.check_output(
        [sys.executable, "-B", path],
        cwd=folder,
        env=env,
        text=True,
    )


def main():
    if args.earlier:
        subprocess.run(
            [sys.executable, "-B", "replay.py", *sys.argv[1:]],
            cwd=here.parent / "average",
            env=env,
            check=True,
        )
    files = sorted(here.glob("*.json"))
    assert len(files) == 2
    if args.tables:
        text = subprocess.check_output(
            ["pdftotext", "-layout", here / "weighted.pdf", "-"]
        ).decode()
        assert hashlib.sha256(b"".join(p.read_bytes() for p in files)).hexdigest() in text
        print("Two tables match the paper.", flush=True)
    names = ["weights_cross", "combined_cross", "windows_cross", "energy_cross"]
    if args.primary:
        names.extend(["weights", "combined", "windows", "energy"])
    for name in names:
        contents = run(name)
        assert contents == (here / (name + ".log")).read_text(), contents
    if args.search:
        with tempfile.TemporaryDirectory() as d:
            for name in ["find_windows", "find_combined"]:
                run(name, d)
            for path in files:
                assert json.loads((Path(d) / path.name).read_text()) == json.loads(path.read_text())
            print("Search reproduced both tables.", flush=True)
    print("All requested weighted exception checks passed.", flush=True)


if __name__ == "__main__":
    main()
