"""Replay all spherical code certificates with one compilation of the C11 verifier."""
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'bounds'))
from inputs import HERE as BOUNDS, ROWS, ref, codes


def prior(n):
    return ref.read(BOUNDS / f'certificates/d{n}.json')


def counts(n):
    return codes(n, False, prior(n).get("extra", []))


def signature(n):
    values = [(str(t), v) for t, v in counts(n)]
    return sha256(json.dumps(values).encode()).hexdigest()


def validate(dims):
    assert set(dims) <= set(ROWS)
    src = ref.proof.HERE / 'calistra/bv3_c11_verifier.c'
    assert sha256(src.read_bytes()).hexdigest() == '2d2675e1eb171aa4d8501f307c9955c95eca46b11024680e3bbc32d7461e13ea'
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / 'bv3'
        subprocess.run(['cc', '-O3', '-std=c11', '-ffp-contract=off', '-fno-fast-math',
                        src, '-lm', '-o', exe], check=True)
        for n in dims:
            entries = [(ref.cap_directory(n, row), row) for row in ROWS[n]['codes']]
            entries.extend((BOUNDS, row) for row in prior(n).get('extra', []))
            checked = []
            if n == 9:
                print('9D invokes de Laat et al. published average count bound of 373.', flush=True)
                assert not entries
                checked = [(ref.Q(1003012, 10**6)**2, 373)]
            for directory, row in entries:
                path, tau, bound = ref.proof.parameters(row, n, directory)
                report = subprocess.run([exe, '--cert', path, '--expect-int', str(bound)],
                                        capture_output=True, text=True)
                assert (report.returncode == 0 and 'C11_INDEPENDENT_CHECK PASS' in report.stdout
                        and f' dim={n} ' in report.stdout), report.stdout + report.stderr
                print(f'PASS {path.name} v < {tau} count <= {bound}', flush=True)
                checked.append((tau, bound))
            assert sorted(checked) == counts(n)
            print(f'{n}D count list PASS {signature(n)}', flush=True)


if __name__ == '__main__':
    validate(list(map(int, sys.argv[1:])) or sorted(ROWS))
