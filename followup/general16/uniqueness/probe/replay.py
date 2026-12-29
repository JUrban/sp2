"""Reproduce the two-model tests. Use --earlier for the parent inequalities."""

import argparse
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

here = Path(__file__).resolve().parent
cyclic = here.parent / "cyclic"
files = {
    cyclic / "data.txt": "5518a5502292b0c8b07e87287ceb7535b96484c70ac4b4ed65cd8ca73cfea38a",
    here / "adjusted.txt": "34712f1c0e1573283a9cccd3ae908df545d40932e6919eec58767dd76e4bb676",
}


def run(folder, script, *args):
    print("Checking", script, *args, flush=True)
    env = os.environ.copy()
    env.pop("PYTHONPATH", None)
    for name in ("OMP", "MKL", "OPENBLAS", "BLIS"):
        env[name + "_NUM_THREADS"] = "1"
    subprocess.run([sys.executable, "-B", script, *args], cwd=folder, check=True, env=env)


def main(earlier, workers):
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    original, adjusted = files
    for file, digest in files.items():
        assert hashlib.sha256(file.read_bytes()).hexdigest() == digest
    a, b = [list(map(int, file.read_text().split())) for file in files]
    assert len(a) == len(b) == 99 and a[:15] == b[:15]
    assert a[16] == -35739758 and b[16] == -24023472 and a[16] < b[16]
    for script in ("gauss.py", "moment.py", "upper.py"):
        run(here, script)
        run(here, script, "--strict")
    if earlier:
        run(here.parent / "minor", "check.py")
        with tempfile.TemporaryDirectory() as temp:
            folder, aux = Path(temp) / "cyclic", Path(temp) / "allradii"
            folder.mkdir()
            aux.mkdir()
            shutil.copyfile(cyclic.parent / "allradii/check.py", aux / "check.py")
            for script in ("plain.py", "certificate.py", "operator_check.py"):
                shutil.copyfile(cyclic / script, folder / script)
            for name in (original, adjusted):
                print("Parent tests on", name.name, flush=True)
                shutil.copyfile(name, folder / "data.txt")
                run(folder, "certificate.py")
                for script in ("plain.py", "operator_check.py"):
                    run(folder, script, "--workers", str(workers))
    print("PASS. Both models.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--earlier", action="store_true")
    parser.add_argument("--workers", type=int, default=4, choices=range(1, 21))
    args = parser.parse_args()
    main(args.earlier, args.workers)
