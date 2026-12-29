"""Verify the axial bounds in dimension sixteen."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

here = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--primary", action="store_true", help="add python-flint checks")
parser.add_argument("--tables", action="store_true", help="verify PDF hashes with pdftotext")
parser.add_argument("--odd", action="store_true", help="include the two binary papers")
parser.add_argument("--earlier", action="store_true", help="include all prerequisites")
parser.add_argument("--search", action="store_true", help="retry two optional numerical fits")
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
env.pop("PYTHONPATH", None)


def run(name, folder=here, target=None):
    cmd = folder / (name + ".py")
    print("Checking", name, flush=True)
    s = subprocess.check_output([sys.executable, "-B", cmd], cwd=folder, env=env, text=True)
    assert (folder / ((target or name) + ".log")).read_text() == s, (cmd, s)


def main():
    files = [here / "shift.json", here / "kernels.json"]
    flags = [s for s in ("--primary", "--tables") if s in sys.argv]
    if args.tables:
        text = subprocess.check_output(["pdftotext", "-layout", here / "axial.pdf", "-"], text=True)
        for file in files:
            assert hashlib.sha256(file.read_bytes()).hexdigest() in text
        print("Both tables match the paper.", flush=True)
    for name in ("section", "high", "amount", "kernel", "kernel_cross", "cylinder"):
        run(name)
    if args.primary:
        run("high_cross")
    if args.search:
        with tempfile.TemporaryDirectory() as folder:
            for file, name in zip(files, ("fit", "fit_kernels")):
                print("Fitting", file.stem, flush=True)
                subprocess.check_output(
                    [sys.executable, "-B", here / (name + ".py")], cwd=folder, env=env
                )
                assert json.loads((Path(folder) / file.name).read_text()) == json.loads(
                    file.read_text()
                )
                print("Reproduced", file.name, flush=True)
    if args.odd or args.earlier:
        subprocess.run(
            [sys.executable, "-B", "replay.py", "--contact", *flags],
            cwd=here.parent / "odd",
            env=env,
            check=True,
        )
    if args.earlier:
        subprocess.run(
            [sys.executable, "-B", "replay.py", "--earlier", *flags],
            cwd=here.parents[1] / "shorter",
            env=env,
            check=True,
        )
    print("All requested axial checks passed.")


if __name__ == "__main__":
    main()
