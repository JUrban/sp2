"""Verify the additional 16-dimensional certificate with the upstream verifier."""

import argparse
import os
import shutil
from pathlib import Path
import tempfile
from kr.upper_bounds import __main__ as verifier

HERE = Path(__file__).resolve().parent
DIGEST = {
    6999: "ec962c2dc1f3e00bd9238e83a94704e920edeedef247ee4916c1dd530c3701a2",
    7026: "2a80982bbb9e6f185fb2cb0ff5559d9468e11a3fe68ae30a9ddd345f2499204d",
    7032: "a59dea8526063e44f206b106367b66b9244ab720ef01c4f05012329ad4b20d02",
    7034: "3ec68045055e026d704cb9127e033a991789b4fc39d2f519a866170b80c61d85",
    7037: "492992b4c884a607bbf207d5e0462c6efd7c9e6f6d61c265af9b1ff218768c46",
    7044: "80bf8f4385fa6577bdaf9cfa82e034d0d9472aafa04b28d7e90863c944610cb6",
    7057: "5551c7d36fc76f5024cf849d6254414597de959e6bbce4edd1855b87ec09963a",
    7091: "766fac6950c8a519725b0912aa2f089b8e03786506bf94b0e9ff13b69620de64",
    7099: "73967924c76fa57290680ccb60dda2665af4dab5017f822ce64b52927d84c0d6",
}


def positive_allowance(header):
    """Use min(1+t,-15t) on the support of both positive meshes in dimension 16."""
    text = header.read_text()
    start = text.index("      bool rank = dimension")
    end = text.index("      // The hinge dominates", start)
    # Either affine upper bound is valid on every piece with nonzero weight.
    text = text[:start] + "      bool rank = side == 0 && 16 * (a + b) > -2 * unit;\n" + text[end:]
    start = text.index("        I budget = rank")
    end = text.index("        if (count) budget", start)
    text = text[:start] + "        I budget = rank ? -15 * t : L;\n" + text[end:]
    header.write_text(text)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument(
        "--combine", action="store_true", help="try a common dyadic blend on crossed hinges"
    )
    parser.add_argument("--bound", type=int, choices=sorted(DIGEST), default=min(DIGEST))
    args = parser.parse_args()
    if not 1 <= args.jobs <= 20:
        parser.error("Use 1 to 20 jobs.")
    data = {"blocks": "neighbors_16.json.xz", "sha256": DIGEST[args.bound], "N": args.bound + 1}
    verifier.ADAPTIVE = HERE / str(args.bound)
    print("Dimension 16, excluding", data["N"], "points. Uncompressed SHA-256", data["sha256"])
    print(
        "Full degree throughout" if "KISSING_FULL_DEGREE" in os.environ else "Allow quintic bounds"
    )
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "triple"
        if args.bound in {6999, 7026, 7032, 7034, 7037, 7044, 7057, 7091}:
            # This input needs more than the default three million boxes.
            limit = {6999: 180000000, 7026: 180000000, 7032: 180000000, 7034: 180000000, 7037: 180000000, 7044: 180000000, 7057: 24000000, 7091: 10000000}[args.bound]
            print("Raising visit limit to", limit)
            files = verifier.HERE
            for header in files.glob("*.hpp"):
                shutil.copyfile(header, Path(tmp) / header.name)
            if args.bound in {6999, 7026, 7032, 7034, 7037, 7044, 7057}:
                print("Both positive meshes use min(1+t,-15t), dimension 16")
                positive_allowance(Path(tmp) / "bisectors.hpp")
            cpp = (files / "triple.cpp").read_text()
            old = "3000000 : 1000000"
            if cpp.count(old) != 1:
                raise ArithmeticError("Unexpected upstream source")
            (Path(tmp) / "triple.cpp").write_text(cpp.replace(old, f"{limit} : 1000000"))
            if args.combine:
                from combine import combine

                print("Allow a common dyadic blend on crossed hinges")
                combine(Path(tmp))
            if args.bound < 7026:
                from tilt import tilted

                print("Add the tilted direction list in the last input block.")
                tilted(Path(tmp), verifier, args.combine)
            verifier.HERE = Path(tmp)
        verifier.compile_checker(exe)
        # Prior value is used only for the preliminary index range check.
        bound, margin, status = verifier.check_direct(16, {"upper": 7117}, data, exe, args.jobs)
    if bound != args.bound or margin <= 0 or not status.startswith("PASS "):
        raise ArithmeticError("Unexpected result")
    print(status, "tau(16) <=", bound, "margin", margin)


if __name__ == "__main__":
    main()
