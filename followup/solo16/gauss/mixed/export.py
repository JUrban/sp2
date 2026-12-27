"""Round one candidate into the exact checker format."""

import numpy as np
from pathlib import Path
import json, sys


def write(src, path, n=16, split=0, start=0):
    x = np.load(src)
    K = int(x["k"]) * (4 if split == 2 else 1)
    if K not in (256, 512, 1024, 2048) or float(x["s"]) != 3:
        raise ArithmeticError("search parameter")
    r = 2 * (K.bit_length() - 1) - n
    data = dict(
        n=n,
        r=r,
        a=int(x["a"]),
        chi=int(x["chi"]),
        split=split,
        start=start,
        roots=int(x["roots"]),
        both=int(x["both"]),
        Z=[[round(float(a) * 10**12) for a in v] for v in x["Z"]],
    )
    Path(path).write_text(json.dumps(data, indent=1) + "\n")


if __name__ == "__main__":
    write(*sys.argv[1:3], *map(int, sys.argv[3:]))
