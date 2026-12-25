"""New inputs for the existing numerical transport. Verification is separate."""
import probes
from probes import HERE, RESEARCH, ProcessPoolExecutor, sha256
import shutil,json
extended=HERE/"new-seeds.json"
def index():
    source=RESEARCH.parents[1]/"calistra-labs_calistra-math-proofs"
    rows=[]
    for n in [12,*range(42,49)]:
        seed,=(source/"kissing-upper-bounds").rglob(f"kissing_d{n}.cert.json")
        rows.append(dict(dimension=n,seed=str(seed.relative_to(source)),sha256=sha256(seed.read_bytes()).hexdigest()))
    return rows

def setup():
    assert index()==json.loads(extended.read_text())
    root=HERE.parent/"scratch/discovery"
    dst=root/"nested_counts_37_20261225"
    (dst/"discovery").mkdir(parents=True,exist_ok=True)
    for name in ("grad.cpp","example.py"):
        shutil.copyfile(probes.script.parent/name,dst/"discovery"/name)
    for src,path in [(probes.script.parent.parent/"calistra",dst/"calistra"),
                     (RESEARCH/"compact_profiles_20261212",root/"compact_profiles_20261212")]:
        if not path.exists():
            path.symlink_to(src,target_is_directory=True)
    (root/"contact_layers_20261225").mkdir(exist_ok=True)
    shutil.copyfile(extended,root/"contact_layers_20261225/seeds.json")
    probes.script=dst/"discovery/example.py"
    # Early Calistra certificates omit this optional metadata field.
    probes.script.write_text(probes.script.read_text().replace('del dc["solver_reference_metadata"]','dc.pop("solver_reference_metadata",None)'))
    probes.seeds.update({r["dimension"]:r for r in index()})

if __name__=="__main__":
    setup()
    trials=[(42,.50044,.011),(44,.5004,.011),(48,.5004,.013),(12,.501,.017),
            (43,.50044,.011),(45,.5004,.012),(46,.5004,.012),(47,.5004,.012)]
    with ProcessPoolExecutor(4) as pool:
        list(pool.map(probes.probe,trials))
