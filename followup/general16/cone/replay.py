"""Check the projected partners paper, the endpoint supplement and optional prerequisites."""

from pathlib import Path
import argparse, hashlib, subprocess, sys, os

home = Path(__file__).resolve().parent
marks = home.parent / "marks"
old = home.parents[1] / "solo16/annulus/partners"


def run(where, file, record, flags=()):
    print("Checking", where.name, file, *flags, flush=True)
    s = subprocess.check_output([sys.executable, "-B", file + ".py", *flags], cwd=where, text=True)
    assert s == (where / (record + ".log")).read_text(), s


def compare(where, stem, files):
    s = subprocess.check_output(["pdftotext", "-layout", where / (stem + ".pdf"), "-"], text=True)
    for name in files:
        assert hashlib.sha256((where / (name + ".json")).read_bytes()).hexdigest() in s
    print("Digests matched", stem, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--primary", action="store_true", help="also run python-flint checks")
    parser.add_argument("--tables", action="store_true", help="compare certificate hashes to PDFs")
    parser.add_argument("--earlier", action="store_true", help="include the previous papers")
    args = parser.parse_args()
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
        raise RuntimeError("Enable assertions")
    if args.earlier:
        subprocess.run([sys.executable, "-B", "replay.py", *sys.argv[1:]], cwd=old, check=True)
    if args.tables:
        compare(marks, "marks", ["lines"])
        compare(home, "cone", ["planes", "kernels"])
    run(home, "height", "height_cross")
    run(home, "second", "second")
    if args.primary:
        run(home, "height", "height", ["--primary"])
        run(home, "check", "check")
    run(marks, "check", "cross")
    run(marks, "endpoints_cross", "ends_cross")
    if args.primary:
        run(marks, "check", "primary", ["--primary"])
        run(marks, "endpoints", "ends")
    print("All requested projected partner checks passed", flush=True)


if __name__ == "__main__":
    main()
