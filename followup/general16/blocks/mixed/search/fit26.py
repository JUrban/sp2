import p26
from finish import fit
import json
import numpy as np
from pathlib import Path

if __name__ == "__main__":
    m = (2, 2, 6, 6)
    c = p26.c

    def attempt(mask, t, strict):
        v = fit(m, mask, t, strict)
        if not v:
            v = fit(m, mask, t, strict, 0.0001)
        if not v:
            v = fit(m, mask, t, strict, 0.00001)
        assert v
        return v

    E = attempt((c >= 4) & (c % 2 == 0), 4096, np.zeros(len(c), bool))
    P = []
    for r in (1, 2):
        for i, (T, count) in enumerate(p26.split(p26.allspaces(r))):
            print(r, i, T, count, flush=True)
            s = p26.lprog(T) < 2048.1
            val = 2048 if s else 4096
            F = attempt(p26.valid(T if s else p26.perp(T)), val, c % 2 == 1)
            P.append([T, val, F])
    Path("table26.json").write_text(
        json.dumps(dict(even=E, spaces=P), separators=(",", ":")) + "\n"
    )
