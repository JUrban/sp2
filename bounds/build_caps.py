"""Recheck spherical-code candidates and save machine-derived integer counts."""
import json,re,subprocess,tempfile,hashlib
from concurrent.futures import ThreadPoolExecutor
from inputs import HERE,ref
from fractions import Fraction
from pathlib import Path
src=ref.proof.HERE/"calistra/bv3_c11_verifier.c"
def check(path):
    d=json.loads(path.read_text())
    n=d["dim"]
    proc=subprocess.run([exe,"--cert",path],capture_output=True,text=True)
    capture=re.search(r"=>  A_s0\((\d+)\) <= (\d+)",proc.stdout)
    if not (proc.returncode==0 and "C11_INDEPENDENT_CHECK PASS" in proc.stdout and capture and int(capture[1])==n):
        print("Rejected",path,proc.stderr[-160:],flush=True)
        return
    cap=float.fromhex(d["s0_hex"])
    result=HERE/"caps"/f"d{n}_{cap}.json"
    compact=(json.dumps(d,separators=(",",":"))+"\n").encode()
    row=dict(file=result.name,count=int(capture[2]),cap=str(Fraction(cap)),sha256=hashlib.sha256(compact).hexdigest())
    result.write_bytes(compact)
    print("New count",n,cap,capture[2],flush=True)
    return n,row
if __name__=="__main__":
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/"verify"
        subprocess.run(["cc","-O3","-std=c11","-ffp-contract=off","-fno-fast-math",src,"-lm","-o",exe],check=True)
        files=sorted((HERE.parent/"scratch/caps").glob("trial*.json"))
        with ThreadPoolExecutor(4) as threads:
            results=list(threads.map(check,files))
    index={}
    for pair in results:
        if pair:
            n,row=pair
            index.setdefault(n,[]).append(row)
    (HERE/"caps.json").write_text(json.dumps(index,indent=2)+"\n")
