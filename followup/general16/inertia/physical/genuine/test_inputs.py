from config_new import *
from angular import evaluate
from common import R, ctx


def test():
    _, _, _, base, costs = evaluate(False, maxcost=400)
    ctx.prec = 640
    if "--create" in sys.argv:
        coeffs = {
            "base": [str(float(x)) for x in base],
            "cost": [str(float(x) * 1.0000000001 + 1e-22) for x in costs],
        }
        (here / "angular.json").write_text(json.dumps(coeffs, indent=2) + "\n")
    t = json.loads((here / "angular.json").read_text())
    a, b = [list(map(common.ball, t[k])) for k in ("base", "cost")]
    assert len(a) == len(b) == common.L
    assert sum(abs(i - j) for i, j in zip(base, a)) < R("1e-10")
    assert all(j > i and j > 0 for i, j in zip(costs, b))
    print("angular ok")


def spatial():
    import physical

    w = json.loads((here / "weights.json").read_text())
    physical.config["R"] = (256, 26)
    physical.verify(w)
    assert (
        common.field("R")(0) > 0 and common.field("upper")(0) < 0 and common.field("lower")(0) > 0
    )
    assert sum(map(common.ball, w["R"].values())) + R("1e-40") < common.C
    print("spatial ok")


if __name__ == "__main__":
    assert __debug__
    test()
    spatial()
