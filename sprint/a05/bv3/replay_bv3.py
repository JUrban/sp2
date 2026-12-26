"""Replay the local witnesses through the combined checker from Astra 06."""
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1] / "a06" / "bv3"))
import strong_verifier as sv

def main(dims):
    if not __debug__:
        raise RuntimeError("Enable assertions for verification.")
    sv.HERE = HERE
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / 'bv3'
        sv.compile_checker(exe)
        for n in dims:
            sv.verify(n,exe)

if __name__ == '__main__':
    main(list(map(int,sys.argv[1:])) or [20,21,22,23])
