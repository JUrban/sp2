"""Repeat the one-site polynomial proof with the contact weights in this directory."""

from pathlib import Path
import sys
import json

root = Path(__file__).resolve().parent
sys.path.insert(0, str(root.parent))
import weight

if not __debug__:
    raise RuntimeError("Enable assertions")


def main(find=False, short=False):
    data = json.loads((root / "factors.json").read_text())
    weight.ROOT = root
    if short:
        weight.CUTOFF = weight.Q(1, 40)
        weight.START = 500000
        weight.ROOT = root / "short"
    weight.P = data["p"]
    weight.L = data["lower"] * weight.UNIT
    assert len(weight.P) == 8 and all(type(v) is int and v >= 0 for v in weight.P)
    assert 320 * weight.at(weight.P, 2) >= weight.L
    if find:
        import project

        project.MINIMUM = data["lower"] + 0.03
        project.PENALTIES = (10000, 50000, 250000, 1250000, 6250000, 31250000)
        for tag in ("B", "V"):
            project.make(tag, weight.START if tag == "B" else 0, weight.TOP)
    else:
        weight.main()


if __name__ == "__main__":
    main("--find" in sys.argv, "--short" in sys.argv)
