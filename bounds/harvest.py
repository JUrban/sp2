"""Incrementally run the C verifier on new cap files. Save only improved integer bounds."""
import json, tempfile, subprocess, sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
import build_caps as build
from inputs import HERE, ref
from hashlib import sha256

def harvest(njobs=3):
    index_path = HERE/"caps.json"
    index = ref.read(index_path) if index_path.exists() else {}
    known={r["sha256"] for rows in index.values() for r in rows}
    files=[]
    for f in sorted((HERE.parent/"scratch/caps").glob("trial*.json")):
        d=ref.read(f)
        compact=(json.dumps(d,separators=(",",":"))+"\n").encode()
        if sha256(compact).hexdigest() not in known:
            files.append(f)
    if not files:
        return []
    with tempfile.TemporaryDirectory() as tmp:
        build.exe=Path(tmp)/"verify"
        subprocess.run(["cc","-O3","-std=c11","-ffp-contract=off","-fno-fast-math",build.src,"-lm","-o",build.exe],check=True)
        with ThreadPoolExecutor(njobs) as threads:
            results=list(threads.map(build.check,files))
    updated=set()
    for pair in results:
        if not pair:
            continue
        n,row=pair
        rows=index.setdefault(str(n),[])
        if any(other["cap"]==row["cap"] for other in rows):
            raise ValueError(f"duplicate cap for {n}D")
        rows.append(row)
        rows.sort(key=lambda t:Fraction(t["cap"]))
        updated.add(n)
    index_path.write_text(json.dumps(index,indent=2,sort_keys=True)+"\n")
    return sorted(updated)

if __name__=="__main__":
    dims=harvest(int(sys.argv[1]) if len(sys.argv)>1 else 3)
    print("Round:",*dims,flush=True)
