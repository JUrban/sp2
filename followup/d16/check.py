"""Replay the 16D witnesses without changing the registered sprint files."""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import factorial
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
HERE = Path(__file__).resolve().parent
SPRINT = HERE.parents[1] / "sprint"
DIGESTS = {
    "opus": "e7fc0d50dcc6bb7ba949e02728d80a552e1a9f86dacbd388ab7f6506b1a30e5f",
    "common": "7e1f7accc7818de49be0071853cf883ea93be5a06b0a89604f0295a70475d8aa",
    "separate": "ac92199e082e90a9faa7d0a14dfa56707c978aeeb57d1bcd285fb3586cd46a7a",
    "dropin": "c1d87a0aa2216a39f4f4fbe7ab5736701952a3db82217845b6ad227a1e40c7f8",
    "refined": "4f8efbc0f4b378ba9cdb018403556270762b5ff281de4862d2ee2cf323aa90ed",
}


def read(name):
    raw = (HERE / f"{name}.json").read_bytes()
    assert sha256(raw).hexdigest() == DIGESTS[name]
    return json.loads(raw)


def exact_endpoint(w):
    # At zero the normalized Laguerre polynomials are all 1.
    z = list(map(Fraction, w["laguerre"]))
    f0 = sum(z)
    h0 = sum((-1)**i * a for i, a in enumerate(z))
    assert f0 > 0 and h0 > 0
    numerator = f0 + Fraction(w["C"]) + sum(map(Fraction, w["costs"]))
    value = (Fraction(w["s0"])/8)**8 * numerator / (factorial(8)*h0)
    upper = Fraction(w["upper"])
    assert upper - Fraction(1, 10**15) <= value < upper
    unit = 10**22
    lo = value * unit // 1
    print("Exact rational expression enclosed between", lo, "and", lo+1, "times 10^-22")


def verify_shifts():
    from certificate import polynomial, Q, dyad, positive
    source = read("opus")
    enhanced = read("separate")
    caps = source["caps"]
    assert caps == read("common")["caps"] == [r["cap"] for r in enhanced["weighted"]]
    assert source["powers"] == read("common")["powers"] == [r["power"] for r in enhanced["weighted"]]
    assert source["self_shift"] == "23/100"
    for record, x in zip(enhanced["weighted"], (333835, -583466, -572831), strict=True):
        cap = record["cap"]
        c = dyad(float.fromhex(cap["s0_hex"]))
        lam = Q(record["self_shift"])
        _, _, f = polynomial(cap, True, lam)
        positive(f, Q(-1), c)
        _, _, larger = polynomial(cap, True, lam + Q(1, 10**7))
        y = Q(x, 10**6)
        assert -1 <= y <= c and larger(y) < 0
        print("Shift PASS", lam, "and the next multiple of 10^-7 fails at", y)
    _, _, test = polynomial(caps[2], True, Q(27, 100))
    assert -Q(170, 1000) < test(y) < -Q(169, 1000)
    print("Third cap at 27/100 fails with -0.170 < f(-0.572831) < -0.169")


def verify_separate(w, exe):
    from strong_verifier import cap, angular, ref, ctx, arb
    from weighted import augment, radial
    from certificate import Q
    assert w["n"] == 16 and not w["prior_counts"] and not w["extra"]
    assert not w["caps"] and not w["shells"] and len(w["weighted"]) == 3
    constraints = []
    for part in w["weighted"]:
        assert set(part) == {"cap", "power", "variance", "correction", "self_shift", "tangent"}
        assert part["variance"] is True and part["correction"] is True
        base, k = part["cap"], part["power"]
        lam, r = Q(part["self_shift"]), Q(part["tangent"])
        assert 0 <= lam <= 1 and 2*r > 1
        t, n = cap(base, 16, exe, k, True, lam)
        (row,) = augment([(t, n, k)], [base], lam)
        gamma = row[-1]
        assert 0 <= gamma <= 1
        # Exact conversion to the same allowance at unit tangent.
        constraints.append((t, n*r*r/(2*r-1), k, gamma/(2*r-1)))
    model = angular(w)
    ctx.prec = 768
    density, pieces = radial(dict(w, tangent="1", correction=True), model, constraints)
    assert 0 < density < arb(ref.rational(w["upper"]))
    print("16D PASS <", w["upper"], "on", model[-1], "angular boxes and", pieces, "radial pieces")


def run(name, method):
    w = read(name)
    print("Checking", name, method, DIGESTS[name], flush=True)
    exact_endpoint(w)
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        certs = folder / "certificates"
        certs.mkdir()
        (certs / "d16.json").write_bytes((HERE / f"{name}.json").read_bytes())
        if method == "independent":
            sys.path.insert(0, str(SPRINT / "a28/bv3"))
            import independent
            import packing
            independent.DIRECTORIES = (certs,)
            packing.packing(16)
        else:
            sys.path.insert(0, str(SPRINT / "a19/bv3"))
            import strong_verifier as sv
            exe = folder / "bv3"
            sv.compile_checker(exe)
            if name in ("separate", "refined"):
                if name == "separate":
                    verify_shifts()
                else:
                    assert read("dropin")["caps"] == [r["cap"] for r in w["weighted"]]
                verify_separate(w, exe)
            else:
                sv.HERE = folder
                sv.verify(16, exe)
    print("PASS", name, method, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=DIGESTS)
    methods = ("primary", "independent")
    parser.add_argument("--method", choices=methods)
    args = parser.parse_args()
    if args.case and args.method:
        run(args.case, args.method)
    else:
        for name in ([args.case] if args.case else DIGESTS):
            for method in ([args.method] if args.method else methods):
                subprocess.run([sys.executable, "-B", str(Path(__file__)),
                                "--case", name, "--method", method], check=True)
