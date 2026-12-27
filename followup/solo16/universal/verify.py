"""Build and run all proof checks. Search packages are not required."""

from pathlib import Path
from tempfile import TemporaryDirectory
import hashlib
import json
import subprocess
import sys
import ucore
import ubasis

here = Path(__file__).resolve().parent


def run(name):
    data = Path(name).read_bytes()
    print("Input", hashlib.sha256(data).hexdigest(), flush=True)
    obj = json.loads(data)
    proof = ucore.Proof(obj)
    ucore.need(obj.get("shares") in (None, "integer", "weighted"))
    flags = []
    if obj.get("shares") in ("integer", "weighted"):
        ucore.need(ucore.Q(obj["e"]) <= ucore.Q(1, 100))
        print("Integer shares and midpoint inequality", flush=True)
        flags = ["-DINTEGER_SHARES"]
        if obj["shares"] == "weighted":
            ucore.need(ucore.Q(obj["T"]) >= ucore.Q(8, 5))
            flags.append("-DWEIGHTED_SHARES")
            print("Weighted spherical correction", flush=True)
    with TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        ft = tmp / "triangle"
        fl = tmp / "long"
        mt = tmp / "triangle.bin"
        ml = tmp / "long.bin"
        with mt.open("wb") as f:
            ucore.Tables(f).emit(proof)
        ubasis.long_input(proof, ml)
        for out in (ft, fl):
            subprocess.run(
                [
                    "g++",
                    "-std=c++20",
                    "-O3",
                    *flags,
                    "-ffp-contract=off",
                    "-fno-fast-math",
                    here / (out.name + ".cc"),
                    "-o",
                    out,
                ],
                check=True,
            )
        for cmd, flag in [
            ([fl, ml], "Certified long-edge domain"),
            ([ft, mt, "0"], "Certified domain 0"),
        ]:
            with subprocess.Popen(cmd, text=True, stdout=subprocess.PIPE) as p:
                done = False
                for line in p.stdout:
                    print(line, end="", flush=True)
                    if flag == line.strip():
                        done = True
                ucore.need(p.wait() == 0 and done, "failed domain", flag)
    print("PASS 16D density <", obj["claim"])


if __name__ == "__main__":
    run(sys.argv[1] if len(sys.argv) > 1 else here / "quadratic" / "claim.json")
