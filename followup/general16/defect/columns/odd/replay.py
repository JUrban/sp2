"""Verify the comparison for odd squared distances in dimension sixteen."""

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
parser.add_argument("--contact", action="store_true", help="include contact theorem")
parser.add_argument("--earlier", action="store_true", help="include contact and annulus proofs")
parser.add_argument("--search", action="store_true", help="retry three optional numerical fits")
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
    files = [here / (k + ".json") for k in ("angular", "energy", "shell")]
    if args.tables:
        text = subprocess.check_output(["pdftotext", "-layout", here / "odd.pdf", "-"], text=True)
        assert hashlib.sha256(b"".join(p.read_bytes() for p in files)).hexdigest() in text
        print("Three tables match the paper.", flush=True)
    for name in ("shell_cross", "angular_cross", "energy", "energy_cross", "prices"):
        run(name)
    if args.primary:
        for name in ("shell", "angular"):
            run(name)
    if args.contact or args.earlier:
        for name in ("simple", "polar", "conditional"):
            run(name, here.parent)
        run("test_binary", here.parent, "primary")
        run("cross_binary", here.parent, "secondary")
    if args.earlier:
        flags = ["--earlier"] + [f for f in ("--primary", "--tables") if f in sys.argv]
        subprocess.run(
            [sys.executable, "-B", "replay.py", *flags],
            cwd=here.parents[3] / "solo16/annulus/weighted",
            env=env,
            check=True,
        )
    if args.search:
        with tempfile.TemporaryDirectory() as folder:
            for file in files:
                print("Fitting", file.stem, flush=True)
                subprocess.check_output(
                    [sys.executable, "-B", here / ("fit_" + file.stem + ".py")], cwd=folder, env=env
                )
                assert json.loads((Path(folder) / file.name).read_text()) == json.loads(
                    file.read_text()
                )
                print("Reproduced", file.name, flush=True)
    print("All requested odd distance checks passed.")


if __name__ == "__main__":
    main()
