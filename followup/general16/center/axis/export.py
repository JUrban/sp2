"""Round the result of an E=0 pilot. Verification is separate."""

from decimal import Decimal
import argparse
import json
from pathlib import Path
import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pilot", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--low")
    parser.add_argument("--tau", default="0.28")
    parser.add_argument("--digits", type=int, default=19)
    parser.add_argument("--trim-axial", action="store_true", help="clip final axial entries at zero")
    args = parser.parse_args()
    with np.load(args.pilot) as z:
        hi = str(float(z["beta"]))
        lo = args.low or (str(float(z["minb"])) if "minb" in z else hi)
        assert 0 < float(lo) <= float(hi)
        unit = 10**args.digits

        def rnd(x):
            if np.ndim(x):
                return [rnd(e) for e in x]
            return round(Decimal.from_float(float(x)) * unit)

        gram = []
        j = 0
        while "M" + str(j) in z:
            M = z["M" + str(j)]
            w = [0.001, 0.18, 2.0, 4.0, 5.0][j] if j < 5 else 4.0
            v = np.full(len(M), w**0.5)
            if len(v) % 2:
                v[0] = 110.0
            T = M * np.outer(v, v)
            gram.append(rnd((T + T.T) * 0.5))
            j += 1
        doc = dict(
            low=lo,
            high=hi,
            tau=args.tau,
            scale=unit,
            radial=rnd(z["z"]),
            axial=rnd(z["axial"]),
            prices=rnd(z["a"]),
            grams=gram,
        )
        if args.trim_axial:
            for a in doc["axial"]:
                a[-1] = min(a[-1], 0)
        print("Numerical objective", z["val"], "from", args.pilot.name)
    args.out.write_text(json.dumps(doc, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
