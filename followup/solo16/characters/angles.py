"""Exact triple tests for the character argument. Uses the kernel code of the kissing proof."""

import sys, json, subprocess, tempfile
from pathlib import Path

root = Path(__file__).resolve().parent
kiss = root.parent / "kissing"
sys.path.insert(0, str(kiss))
from check import Test, cheb, x, y, z, one, Q, require, encode


def parse(path):
    data = json.loads(Path(path).read_text())
    beta = Q(*data["beta"])
    data = data["records"]
    require(Q(7, 10) <= beta < 1 and len(data) == 2)
    for rec, (lo, hi) in zip(data, ((1100, 2020), (2021, 2160))):
        require((rec["n0"], rec["n1"]) == (lo, hi))
        for key in ("z", "b", "u", "v"):
            require(len(rec[key]) >= 3 and all(type(c) is int for c in rec[key]))
        require(all(type(rec[k]) is int for k in ("q", "lam", "rho")))
        require(rec["q"] > 0)
    return data, 1 - beta / 4


def regions(g, a, b, t):

    o = (0, 0, 0)
    d = (0, 0, t)
    e = (0, t, t)
    f = (t, t, t)
    r = (2 - 2 * t, t, t)
    s = (1 - t / 2, 1 - t / 2, t)
    w = (Q(2, 3),) * 3
    h = g.compose(x, y, -z)
    return [
        (g, (o, d, e, f)),
        (h, (o, d, e, r)),
        (h, (o, d, s, r)),
        (h, (o, r, s, w)),
        (a, (o, (0, t, 0), (t / 2, t / 2, 0))),
        (b, ((1 - t, 0, 0), (Q(1, 2), 0, 0))),
    ]


def build(info, n, h):
    # Use the same projected kernel and diagonal as in the kissing proof.
    # The exceptional charge is now supplied, so test its inequality separately.
    T = Test(dict(info, n=2161))
    T.n = n
    T.q = one * info["q"]
    u = info["u"]
    v = info["v"]

    def U(t):
        H = cheb(t * (1 / h), 2 * (len(u) - 2))[::2]
        return sum(a * b for a, b in zip(u[:-1], H))

    def C(a, b, c, k=0):
        v = (a, b, c)
        w = sum(u[-1] if j < k else U(t) for j, t in enumerate(v))
        w -= 3 * (info["lam"] + Q(sum(info["b"]), n - 1))
        return T.C(a, b, c, k) + w * Q(1, 3 * (n - 2))

    exc = info["q"] - C(one, one, -one, 3)
    end = -C(one, one, one, 3) - 3 * C(one, one, 0 * one, 2) - v[-1]
    require(exc.is_constant() and exc(0, 0, 0) > 0, "exception", n)
    require(end.is_constant() and end(0, 0, 0) > 0, "endpoint", n)
    g = -C(x, y, z)
    a = -(C(one, x, -y, 1) + C(one, x, x + y, 1) + C(one, y, x + y, 1))
    # V(2x)+V(2-2x) has no odd terms, including the jump at 2x=1.
    d = sum(h * j for h, j in zip(v[:-1:2], cheb((2 * x - 1) * (1 / (2 * h - 1)), len(v) - 2)[::2]))
    b = -(2 * C(one, x, x - 1, 1) + C(one, one, x, 2) + C(one, one, 1 - x, 2) + Q(2, 3) * d)
    return regions(g, a, b, h)


def run(path):
    data, h = parse(path)
    with tempfile.TemporaryDirectory() as temp:
        exe = Path(temp) / "simplex"
        subprocess.run(["c++", "-std=c++20", "-O3", kiss / "simplex.cc", "-o", exe], check=True)
        for rec in data:
            for n in (rec["n0"], rec["n1"]):
                for j, (p, vertices) in enumerate(build(rec, n, h)):
                    print(n, j, len(p), "terms", flush=True)
                    subprocess.run(
                        [exe], input="\n".join(encode(p, vertices)) + "\n", text=True, check=True
                    )
    print("All matrix, triangle and angular tests PASS")


if __name__ == "__main__":
    run(Path(sys.argv[1]) if len(sys.argv) > 1 else root / "joint.json")
