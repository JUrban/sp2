"""Build a standalone ZIP for the density check from a local commit."""

from pathlib import Path
import subprocess
import sys
import zipfile

root = Path(__file__).resolve().parents[3]
base = "followup/general16/"
source = "external/alexlegeartis_SpherePackings/research/nested_counts_37_20261225/calistra/"
parts = [
    base + name for name in "overlap trace diamond varying rank obtuse volume radial".split()
] + ["followup/solo16/universal", "followup/solo16/*.py", "sprint/a19/bv3", "sprint/a28/bv3"]


def git(*args):
    return subprocess.check_output(["git", *args], cwd=root)


if __name__ == "__main__":
    path = Path(sys.argv[1]).absolute()
    section = "overlap" if len(sys.argv) < 3 else sys.argv[2]
    if section == "tapered":
        parts.extend(
            base + name for name in (
                "flat", "tapered", "tier/fit.patch", "tier/fit.npz", "tier/profile.py",
                "tier/triangle_profile.py", "angular/record", "mean280/taper/direction.pdf",
                "mean280/taper/direction.tex", "mean280/taper/directions.md",
                "mean280/taper/rank.md", "mean280/taper/total",
                "response/data/b500.json", "response/data/b517.json",
            )
        )
    elif section == "tier":
        parts.extend(
            base + name for name in (
                "flat", "tier", "angular/record", "angular/soft/shell", "angular/soft/grouped",
                "angular/soft/weighted.md", "angular/soft/caps.md", "angular/soft/caps.py",
                "angular/soft/inversion.md",
            )
        )
    elif section == "flat":
        parts.append(base + section)
    elif section != "overlap":
        raise ValueError(section)
    rev = git("rev-parse", "HEAD").decode("ascii").strip()
    git("archive", "--prefix=sp2/", "-o", str(path), rev, "--", *parts)
    with zipfile.ZipFile(root / "deliverables/replay-inputs.zip") as src:
        with zipfile.ZipFile(path, "a", compression=zipfile.ZIP_DEFLATED) as out:
            for name in ("bv3_c11_verifier.c", "LICENSE"):
                out.writestr("sp2/" + source + name, src.read(source + name))
            out.writestr(
                "sp2/START-HERE.txt",
                f"Read followup/general16/{section}/README.md\n"
                "The pinned C verifier is already unpacked.\nCommit " + rev + "\n",
            )
    print(path, rev)
