"""Common external data entry points. No numerical optimizer imported here."""
from pathlib import Path
import sys
import json

HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parent / "external/alexlegeartis_SpherePackings/research"
sys.path.insert(0, str(RESEARCH))
from contact_layers_20261225 import verify as ref

ROWS = {r["dimension"]: r for r in ref.read(ref.HERE / "results.json")}

def data(n):
    k = ref.kernel(n)
    r = ref.read(ref.HERE / f"radial/d{n}.json")
    return k, r, ROWS[n]

def codes(n, replay):
    if n == 9:
        return [(ref.Q(1003012, 1000000)**2, 373)]
    result = []
    for directory in (ref.HERE, ref.proof.HERE):
        entries = [r for r in ROWS[n]["codes"] if ref.cap_directory(n, r) == directory]
        if not entries:
            continue
        if replay:
            result.extend(ref.proof.check_codes(entries, 1, n, directory))
        else:
            result.extend(ref.proof.parameters(r, n, directory)[1:] for r in entries)
    return result
