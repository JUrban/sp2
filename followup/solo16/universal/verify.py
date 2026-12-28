"""Build and run all proof checks. Search packages are not required."""

from pathlib import Path
from tempfile import TemporaryDirectory
import hashlib
import json
import subprocess
import argparse
import sys
from concurrent.futures import ThreadPoolExecutor
import ucore
import ubasis

here = Path(__file__).resolve().parent


def run(name, jobs=1):
    ucore.need(1 <= jobs <= 64)
    data = Path(name).read_bytes()
    print("Input", hashlib.sha256(data).hexdigest(), flush=True)
    obj = json.loads(data)
    proof = ucore.Proof(obj)
    ucore.need(obj.get("shares") in (None, "integer", "weighted", "obtuse", "rank", "adaptive", "trace", "wide", "flat"))
    flags = []
    if obj.get("shares") in ("adaptive", "trace", "wide", "flat"):
        a = obj["neck"]
        ucore.need(type(a) == int and 0 < a <= (25000 if obj["shares"] in ("wide", "flat") else 9000))
        ucore.need(ucore.Q(a, 10**6) <= ucore.Q(obj["e"]) <= ucore.Q(1, 25))
        ucore.need(ucore.Q(obj["T"]) >= ucore.Q(8, 5))
        flags.append(f"-DADAPTIVE={a}")
        if obj["shares"] in ("trace", "wide", "flat"):
            mode = {"trace": 1, "wide": 2, "flat": 3}[obj["shares"]]
            flags.append(f"-DTRACE_SHARES={mode}")
            print("Cubic trace bound", mode, flush=True)
        print("Linear taper with variable width", a, flush=True)
    elif obj.get("shares") in ("integer", "weighted", "obtuse", "rank"):
        ucore.need(ucore.Q(obj["e"]) <= ucore.Q(1, 100))
        print("Integer shares and midpoint inequality", flush=True)
        flags = ["-DINTEGER_SHARES"]
        if obj["shares"] in ("weighted", "obtuse", "rank"):
            ucore.need(ucore.Q(obj["T"]) >= ucore.Q(8, 5))
            if obj["shares"] in ("obtuse", "rank"):
                flags.append("-DOBTUSE_SHARES")
                print("Obtuse projection and integer taper", flush=True)
            if obj["shares"] == "rank":
                flags.append("-DRANK_SHARES")
                print("Affine dependencies and weighted lens counts", flush=True)
            flags.append("-DWEIGHTED_SHARES")
            print("Weighted spherical correction", flush=True)
    with TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        if "diamond" in obj:
            folder = here.parents[1] / "general16" / "diamond"
            outfile = tmp / "values.json"
            subprocess.run([sys.executable, "-B", folder / "table.py", outfile], check=True)
            ucore.need(outfile.read_bytes() == (folder / "table.json").read_bytes())
            text = ",".join(str(x) for x in json.loads(outfile.read_text()))
            (tmp / "diamond_knots.h").write_text("constexpr int knots[1511] = {" + text + "};\n")
            flags.extend(["-I", str(tmp), "-DDIAMOND=" + str(obj["diamond"])])
            print("Four-point price", obj["diamond"], flush=True)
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

        def check(cmd, flag):
            with subprocess.Popen(cmd, text=True, stdout=subprocess.PIPE) as p:
                done = False
                for line in p.stdout:
                    print(line, end="", flush=True)
                    if flag == line.strip():
                        done = True
                ucore.need(p.wait() == 0 and done, "failed domain", flag)

        check([fl, ml], "Certified long-edge domain")
        if jobs == 1:
            check([ft, mt, "0"], "Certified domain 0")
        else:

            def part(n):
                check([ft, mt, "0", str(n), str(jobs)], f"Certified part {n} of {jobs} in domain 0")

            with ThreadPoolExecutor(max_workers=jobs) as pool:
                list(pool.map(part, range(jobs)))
            print("Certified domain 0")
    print("PASS 16D density <", obj["claim"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("input", type=Path, nargs="?", default=here / "weighted9" / "claim.json")
    parser.add_argument(
        "--jobs", type=int, default=1, help="parallel workers for the triangle test"
    )
    args = parser.parse_args()
    run(args.input, args.jobs)
