"""Generate additional trial code caps from Kravatskiy's published seed transport."""
from inputs import HERE, RESEARCH, ref
from concurrent.futures import ProcessPoolExecutor
from subprocess import run
from hashlib import sha256
import sys
import time
seeds = {r["dimension"]: r for r in ref.read(ref.HERE/"seeds.json")}
script=RESEARCH/"nested_counts_37_20261225/discovery/example.py"
dest=HERE.parent/"scratch/caps"
def probe(trial):
    n,cap,growth=trial
    seed=seeds[n]
    src=RESEARCH.parents[1]/"calistra-labs_calistra-math-proofs"/seed["seed"]
    assert sha256(src.read_bytes()).hexdigest()==seed["sha256"]
    dest.mkdir(exist_ok=True,parents=True)
    prefix=dest/f"trial{n}_{cap}_{growth}"
    out=str(prefix)+".json"
    start=time.monotonic()
    with open(str(prefix)+".log","w") as log:
        proc=run([sys.executable,script,src,out,"--batch","--cap",str(cap),"--growth",str(growth)],stdout=log,stderr=log)
    print(trial,proc.returncode,round(time.monotonic()-start,1),flush=True)
if __name__=="__main__":
    with ProcessPoolExecutor(7) as workers:
        list(workers.map(probe,[(34,.50025,.006),(36,.5005,.012),(31,.50055,.011),(18,.5005,.008),(26,.50048,.009),(40,.50022,.006),(33,.50022,.0055)]))
