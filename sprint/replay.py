"""Replay the numerical inputs to the second-sprint proofs from a source snapshot."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from time import monotonic

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
ENV = dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
           OMP_NUM_THREADS="1", PYTHONPATH=str(ROOT), PYTHONDONTWRITEBYTECODE="1")
if not __debug__ or ENV.get("PYTHONOPTIMIZE"):
    raise RuntimeError("Enable assertions for every verifier")


def scripts(folder, names):
    return [f"{folder}/{name}.py" for name in names.split()]


# Each group runs sequentially. Groups can run independently.
GROUPS = {
    "table": ["merge.py","rates.py"],
    "modal": ["a36/modal.py", "a36/batch.py"],
    "contracted": ["a36/high/replay.py", "a36/high/compare.py"],
    "integer": ["a30/high/test_dyadic.py", "a30/high/check.py --match",
                "a30/high/check.py --through 1260"],
    "compact51": ["a18/check.py --geometry 51"],
    "compact": ["a18/check.py --geometry --reuse-51"],
    "blocks": ["a35/replay.py"],
    "shells": ["a09/replay.py"],
    "neighbors": ["a09/strong/strong_verifier.py", "a19/bv3/strong_verifier.py"],
    "joint": ["a02/bv3/jcheck.py 9 10 11 12"],
    "refit": ["a06/bv3/strong_verifier.py"],
    "counts": ["a32/local_counts.py"],
    "repriced": ["a32/reopt_final.py"],
    "five": ["a44/audit.py","a44/d5/proof.py"],
    "six": ["a44/d6/refined/proof.py --full", "a45/verify.py"],
    "exterior": ["a19/certify.py", "a39/five_six.py", "a39/seven.py", "a45/d7/localized_verify.py"],
    "exponent": scripts("a37/improve","caps pos saddle packet transfer gain") +
        scripts("a55","envelope crossing detour") + ["lead/paired/cert.py","lead/shallow/cert.py"],
    "adaptive": scripts("lead/adaptive","cert threshold near rate_check"),
    "review": scripts("a52/adaptive","arcs geometry scalars"),
    "uniform": scripts("a57","finite uniform") + ["a57/strong/replay.py"],
    "rational": scripts("a37/ratio","caps saddle packet transfer angular") + ["lead/final/cert.py"],
    "secant": ["a37/ratio/caps.py"] + scripts("a37/ratio/secant","saddle packet transfer angular") +
        ["lead/secant/cert.py"],
    "window": scripts("a55/wide","envelope") +
        scripts("a55/wide/laplace","caps_check kernel_check packet_check contour signed") +
        scripts("a55/wide/window","kernel rays"),
    "disc": scripts("a55/wide/disc","check_kernel check_edges check"),
    "threshold": scripts("a55","product bank") + scripts("a52/lower","envelope packet wide results"),
    "layers": scripts("a46/hybrid/binary","multiplicity charge conflicts") + ["a46/rotated/check.py"],
    "planar": ["a07/general2/far.py 49700000 9011 2 8 3000000",
               "a07/general2/run.py 49555000 9011 200000 4096 4506"],
    "hadamard": scripts("a17/rotation","check_mixed check_block orbit"),
    "coupled": ["lead/line/coupled/verify.py","a17/rotation/coupled/check_coupled.py","a17/rotation/multi/check.py"] +
        scripts("a53/four","supplement primary"),
    "four": scripts("a53/four","cost list mixed double") + ["a53/four/star.cpp", "a53/three/round.cpp"],
    "line": ["a17/check_line14.py","a17/check_cover13.py","a17/three/check.py",
             "lead/line/double.py","lead/line/check_triple.py"],
    "continuation": ["lead/continuation/intervals.py"],
    "fifteen": ["a17/rotation/fifteen/check.py"],
    "patches": ["../constructions/kummer26/verify_supercells.py"] +
        scripts("a10","patch codes leech antipodes") + ["a47/check_kummer.py"],
    "line_extra": scripts("a17","check check_equality check_local check13 check_vacancies"),
    "stock": scripts("a16","check split_check low_check supports_check"),
    "stability": scripts("a08","verify verify_global") + scripts("a49","two mixed supports transversal star angular"),
    "omissions": scripts("a47/stars","sixholes"),
    "stars": scripts("a11","sharp gaps rigid extension triangle") +
        scripts("a48","triangle low cross propagate exceptional sources align5 nearest5 margins graph") +
        scripts("a47/stars","shells cliques sturm cuts strong seven"),
}
TABLE = ("modal","blocks","integer","compact51","compact","contracted","shells","neighbors","joint","refit","five","six","exterior","counts","repriced","table")


def manifest():
    path=ROOT/"SHA256SUMS"
    if not path.exists():
        print("No snapshot manifest in this checkout",flush=True)
        return
    seen=set()
    for line in path.read_text().splitlines():
        digest,name=line.split("  ",1)
        file=(ROOT/name).resolve()
        assert file.is_relative_to(ROOT) and file not in seen
        assert sha256(file.read_bytes()).hexdigest()==digest,name
        seen.add(file)
    print("Snapshot hashes verified",len(seen),flush=True)


def inventory():
    def rows(name):
        with (HERE/name).open() as f:
            yield from csv.DictReader(f)

    for r in rows("a09/results.csv"):
        raw=(HERE/"a09/certificates"/("d"+r["n"]+".json")).read_bytes()
        assert sha256(raw).hexdigest()==r["sha256"]
        assert json.loads(raw)["upper"]==r["upper"]
    by_dimension={}
    for file in ("modal","batches"):
        for r in rows(f"a36/{file}.csv"):
            for offset,upper in enumerate(r["upper"].split()):
                n=int(r["dimension"])-offset
                assert n not in by_dimension and 279<=n<=4096
                by_dimension[n]=upper
    assert [(int(r["dimension"]),r["upper"]) for r in rows("a36/bounds.csv")]==sorted(by_dimension.items())
    print("Shell hashes and expanded scalar table verified",flush=True)


def execute(group, logs):
    start=monotonic()
    for index,spec in enumerate(GROUPS[group]):
        entry,*args=spec.split()
        cmd=[sys.executable,"-B","-u",str(HERE/entry),*args]
        name=f"{group}-{index+1:02d}-{Path(entry).stem}.log"
        output=(logs/name).open("w+b") if logs else tempfile.TemporaryFile()
        with output:
            print("Running",group,spec,flush=True)
            with tempfile.TemporaryDirectory() as work:
                if entry.endswith(".cpp"):
                    cmd=[str(Path(work)/"check")]
                    subprocess.run(["g++","-std=c++17","-O3","-ftrapv","-Wall","-Wextra",str(HERE/entry),"-o",cmd[0]],check=True)
                result=subprocess.run(cmd,cwd=ROOT,env=ENV,stdout=output,stderr=subprocess.STDOUT)
            if group=="integer" and "--through" in args and result.returncode==0:
                output.seek(0)
                assert output.read()==(HERE/"a30/high/verified.csv").read_bytes()
            output.seek(max(0,output.tell()-4096))
            tail=output.read().decode(errors="replace").strip()
        if result.returncode:
            raise RuntimeError(f"{spec} exited {result.returncode}\n{tail}")
        if tail: print(group,tail.splitlines()[-1][-155:],flush=True)
    print("PASS",group,round(monotonic()-start,1),"seconds",flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scope",action="append",choices=(*GROUPS,"finite"),
                        help="Repeat to combine groups. 'finite' runs all finite table inputs.")
    parser.add_argument("--jobs",type=int,default=1,help="Number of simultaneous groups")
    parser.add_argument("--logs",type=Path,help="Directory for detailed output from each check")
    parser.add_argument("--list",action="store_true",help="Print the checks without running them")
    options=parser.parse_args()
    if options.jobs<1:parser.error("--jobs must be positive")
    groups=[]
    for group in options.scope or GROUPS:
        groups.extend(TABLE if group=="finite" else [group])
    groups=list(dict.fromkeys(groups))
    if options.list:
        for group in groups:
            print(group,*GROUPS[group])
        return
    if options.logs:
        options.logs.mkdir(exist_ok=True,parents=True)
    manifest()
    inventory()
    failures=[]
    with ThreadPoolExecutor(max_workers=options.jobs) as pool:
        tasks={pool.submit(execute,group,options.logs):group for group in groups}
        for task in as_completed(tasks):
            try:
                task.result()
            except Exception as error:
                print("ERROR",tasks[task],error,file=sys.stderr,flush=True)
                failures.append(tasks[task])
    if failures: raise SystemExit("Failed checks in "+", ".join(failures))
    print("All requested groups passed",", ".join(groups))


if __name__=="__main__":
    main()
