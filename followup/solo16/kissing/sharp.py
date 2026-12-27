"""Sharp bound and equality certificate for lattice kissing in dimension 16."""

from check import Test, Q, x, y, z, require, regions, encode
from flint import fmpq_mat
from pathlib import Path
import tempfile, subprocess, sys, json

radius_bits = 12


class Sharp(Test):
    n_required = 2160


def local(p, pt):
    # Positive quadratic part minus an absolute bound on the remainder.
    n = len(pt)
    V = tuple(Q(i, 2) for i in pt) + (0,) * (3 - n)
    A = p.compose(*[v + w for v, w in zip((x, y, z), V)]).to_dict()
    require(min(map(sum, A)) == 2, "wrong order", pt)
    require(all(sum(i[n:]) == 0 for i in A), "unexpected variable")

    def term(i, j):
        e = tuple(int(k == i) + int(k == j) for k in range(3))
        return A.get(e, Q(0)) / (2 if i != j else 1)

    H = fmpq_mat([[term(i, j) for i in range(n)] for j in range(n)])
    R = sum(abs(c) * Q(1, 2 ** (radius_bits * (sum(i) - 2))) for i, c in A.items() if sum(i) > 2)
    for i in range(n):
        H[i, i] -= R
    for i in range(1, n + 1):
        require(fmpq_mat([r[:i] for r in H.tolist()[:i]]).det() > 0, "Taylor bound", pt, i)
    return V


def six(v):
    require(all(6 * x == int(6 * x) for x in v))
    return " ".join(str(int(6 * x)) for x in v)


def run(src):
    c = Sharp(json.loads(src.read_text()))
    g, a, b, h = c.polys()
    require(h.is_zero(), "endpoint")
    require(all(i > 0 for i in c.b), "scalar harmonics")
    print("Five Gram tests, exceptional charge", c.q, "and endpoint pass", flush=True)
    root = Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory() as d:
        exe = Path(d) / "simplex"
        subprocess.run(["c++", "-std=c++20", "-O3", root / "simplex.cc", "-o", exe], check=True)
        for i, (p, v) in enumerate(regions((g, a, b))):
            pts = (
                [(0, 0, 0), (0, 0, 1), (0, 1, 1), (1, 1, 1)]
                if i < 3
                else [(0, 0), (0, 1)]
                if i == 3
                else [(1,)]
            )
            V = [local(p, q) for q in pts]
            r = [six(t) for t in v] + [f"{len(V)} {radius_bits}"] + [six(t) for t in V]
            txt = "\n".join(list(encode(p, v, local=True)) + r) + "\n"
            print("Region", i, "terms", len(p), "local tests", len(V), flush=True)
            subprocess.run([exe, "local"], input=txt, text=True, check=True)
    print("SHARP PASS")


if __name__ == "__main__":
    run(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("equality.json"))
