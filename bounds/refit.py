"""Refit the contact candidate after adding new integer spherical counts."""
from search import HERE, run, ROWS, F
from inputs import ref
from concurrent.futures import ProcessPoolExecutor
import sys
def fit_counts(n):
    rows = ref.read(HERE/"caps.json")[str(n)]
    amplitude = 1.002 if n<=30 else 1.003
    return run(n, amplitude, extra=rows)
if __name__=="__main__":
    with ProcessPoolExecutor(3) as pool:
        list(pool.map(fit_counts, map(int,sys.argv[1:] or ref.read(HERE/"caps.json"))))
