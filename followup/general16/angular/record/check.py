"""Verify the additional 16-dimensional certificate with the upstream verifier."""
import argparse
import os
from pathlib import Path
import tempfile
from kr.upper_bounds import __main__ as verifier

HERE = Path(__file__).resolve().parent
DIGEST = {7099: "73967924c76fa57290680ccb60dda2665af4dab5017f822ce64b52927d84c0d6"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--bound", type=int, choices=sorted(DIGEST), default=min(DIGEST))
    args = parser.parse_args()
    if not 1 <= args.jobs <= 20:
        parser.error("Use 1 to 20 jobs.")
    data = {"blocks": "neighbors_16.json.xz", "sha256": DIGEST[args.bound], "N": args.bound + 1}
    verifier.ADAPTIVE = HERE / str(args.bound)
    print("Dimension 16, excluding", data["N"], "points. Uncompressed SHA-256", data["sha256"])
    print("Full degree throughout" if "KISSING_FULL_DEGREE" in os.environ else "Allow quintic bounds")
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "triple"
        verifier.compile_checker(exe)
        # Prior value is used only for the preliminary index range check.
        bound, margin, status = verifier.check_direct(16, {"upper": 7117}, data, exe, args.jobs)
    if bound != args.bound or margin <= 0 or not status.startswith("PASS "):
        raise ArithmeticError("Unexpected result")
    print(status, "tau(16) <=", bound, "margin", margin)


if __name__ == "__main__":
    main()
