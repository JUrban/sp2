"""First reproducible sweep. Adjust the common amplitude according to the count regime."""
from concurrent.futures import ProcessPoolExecutor
from search import ROWS, run
def test(n):
    amp = (1.001 if n<13 or n>41 else 1.004 if n in [16,37] else 1.002)
    run(n, amp)
if __name__=="__main__":
    with ProcessPoolExecutor(7) as workers:
        list(workers.map(test, ROWS))
