"""Export once, then verify the rational bounds on the angular factors."""

import json
import sys
from polynomial import here, robust, ball, R, ctx


def entries():
    data = json.loads((here / "angular.json").read_text())
    a, b = [list(map(ball, data[key])) for key in ("base", "cost")]
    assert len(a) == len(b) == 70
    return a, b


if __name__ == "__main__":
    assert __debug__
    _, _, _, u, v = robust.evaluate(False, maxcost=57)
    ctx.prec = 780
    if "--create" in sys.argv:
        data = {
            "base": [str(float(x)) for x in u],
            "cost": [str(float(x) * 1.0000000001 + 1e-22) for x in v],
        }
        (here / "angular.json").write_text(json.dumps(data, indent=2) + "\n")
    a, b = entries()
    err = sum(abs(i - j) for i, j in zip(u, a))
    print("base l1 error", float(err), "max cost", max(map(float, b)))
    assert err < R("1e-10")
    assert all(j > i and j > 0 for i, j in zip(v, b))
    print("PASS")
