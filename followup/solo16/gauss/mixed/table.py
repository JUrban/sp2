"""Manifest of nonsymbolic lemmas, including inputs and strict thresholds."""

from pathlib import Path
import json, sys

# stem, n, r, a, ternary sign times (1+nullity), auxiliary prime, start, roots, degree, target
rows = """
r0       16 0 0  0 0  0  0 57 426
r2       16 2 0  0 0  0  0 57 380
section  15 1 0  0 0  0  0 81 508
section3 15 3 0  0 0  0  0 47 445
cap18    16 0 0  0 0  0 18 57 140
cap20    16 2 0  0 0  0 20 57 118
cap20z   16 2 1  0 0  0 20 57 127
r4m      16 4 0  0 0  0 24 57 92
r4zm     16 4 1  0 0  0 24 57 104
cap24    16 4 1  1 0  0 24 47 115
cap44n   16 2 1 -1 0  0 44 47 58
cap44p   16 2 1  1 0  0 44 47 58
e0p      16 0 0  1 0  0  0 47 526
e0n      16 0 0 -1 0  0  0 55 524
e1p      16 0 0  2 3 -2  0 59 476
e1n      16 0 0 -2 0  0  0 57 508
e1pz     16 0 2  2 3 -2  0 57 520
e14p     16 0 0  2 3  4  0 57 491
e2p      16 0 0  3 0  0  0 47 491
e2n      16 0 0 -3 0  0  0 47 477
o0p      16 2 0  1 2  9  0 47 547
o0n      16 2 0 -1 2  9  0 47 513
o1p      16 2 0  2 2  9  0 47 479
o1n      16 2 0 -2 2  9  0 47 492
o2p      16 2 0  3 2  9  0 57 544
o2n      16 2 0 -3 2  9  0 53 486
z0p      16 2 1  1 0  0  0 57 528
z0n      16 2 1 -1 0  0  0 47 512
z1p      16 2 1  2 0  0  0 57 455
z1n      16 2 1 -2 3 -2  0 57 511
z18p     16 2 1  2 3  8  0 71 496
z2p      16 2 1  3 3 -2  0 57 517
z2n      16 2 1 -3 3 -2  0 57 511
""".strip().splitlines()


def run(mode):
    here = Path(__file__).resolve().parent
    if mode == "primary":
        from check import check as verify
    elif mode == "second":
        from crosscheck import audit as verify
    elif mode != "tex":
        raise ValueError(mode)
    for i, line in enumerate(rows):
        name, *params = line.split()
        n, r, a, ch, p, start, b, degree, target = map(int, params)
        path = here / (name + ".json")
        cert = json.loads(path.read_text())
        zs = cert.pop("Z")
        expected = dict(n=n, r=r, a=a, chi=ch, split=p, start=start, roots=b, both=0)
        if cert != expected or not all(len(z) == degree + 1 for z in zs):
            raise ArithmeticError("mismatched parameters", name)
        if mode == "tex":
            if i in (4, 12, 20, 26):
                print(r"\midrule")
            print(r"\code{" + name + "} & " + " & ".join("$" + z + "$" for z in params) + r" \\")
        else:
            d = verify(path.relative_to(here) if here == Path.cwd() else path)
            if not d > target:
                raise ArithmeticError(name, target)
    if mode != "tex":
        print("All", len(rows), "strict determinant comparisons PASS")


if __name__ == "__main__":
    run(sys.argv[1] if len(sys.argv) > 1 else "primary")
