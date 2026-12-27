"""Run the numerical checks for Three short distances in dimension sixteen."""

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
    shared = name.startswith(("angular", "lines"))
    path = (here.parent / "paired" if shared else here) / (name + ".py")
    print("Checking", name, flush=True)
    return subprocess.check_output(
        [sys.executable, "-B", path, *(["--wide"] if shared else [])],
        cwd=folder,
        env=env,
        text=True,
    )


def main():
    if args.earlier:
        subprocess.run(
            [sys.executable, "-B", "replay.py", *sys.argv[1:]],
            cwd=here.parent / "angles",
            env=env,
            check=True,
        )
    if args.tables:
        text = subprocess.check_output(["pdftotext", "-layout", here / "wide.pdf", "-"]).decode()
        assert hashlib.sha256((here / "lines.json").read_bytes()).hexdigest() in text
        print("Angular coefficient digest matches the paper.", flush=True)
    for name in ["crosscheck", "check"] if args.primary else ["crosscheck"]:
        extra = "_cross" if name == "crosscheck" else ""
        for code in (name, "ends" + extra, "lines" + extra, "angular" + extra):
            contents = run(code)
            assert contents == (here / (code + ".log")).read_text(), contents
    if args.search:
        with tempfile.TemporaryDirectory() as d:
            run("find_lines", d)
            assert json.loads((Path(d) / "lines.json").read_text()) == json.loads(
                (here / "lines.json").read_text()
            )
            print("Search reproduced all angular coefficients.")
    print("All requested wide interval checks passed.")


if __name__ == "__main__":
    main()
