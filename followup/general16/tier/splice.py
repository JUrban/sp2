"""Optional radial refit on the complete interval [1,4+2e]. Numerical only."""

from pathlib import Path
from runpy import run_path
import json
import sys
import numpy as np

here = Path(__file__).resolve().parent
L = run_path(str(here.parent / "radial" / "search.py"))["L"]


class Refit(L):
    def __init__(self, file, d, finite):
        super().__init__(d, finite, file)
        self.obj[-1] += np.dot(self.a["nu"], [7031, 7161, 7670, 7220, 7244]) / 65535

    def row(self, j, x):
        return super().row(0 if j == 3 else j, x)


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    d = int(sys.argv[2]) if len(sys.argv) > 2 else 103
    for finite, name in [(False, "z"), (True, "finite")]:
        t = Refit(folder / "fit.npz", d, finite).run()
        new = json.dumps(t, indent=2) + "\n"
        target = folder / (name + ".json")
        if target.exists():
            print(name, "matches", new == target.read_text())
        else:
            target.write_text(new)
