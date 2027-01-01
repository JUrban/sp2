"""Generate and run integer jobs. Scratch outputs can be removed after the check."""

import concurrent.futures
import subprocess
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import propagate as pr
from time import perf_counter


def chunks(C, max_jobs=112):
    for (i, j), A in sorted(C.items()):
        n = (len(A) + max_jobs - 1) // max_jobs
        for k in range(n):
            yield i, j, k, list(A.items())[k::n]


def file(path, i, j, k):
    return path / f"gram-{i}-{j}-{k}.out"


def run(data, binary, path, threads, top=999, start=28, cut=120):
    t0 = perf_counter()
    path.mkdir(parents=True, exist_ok=True)
    bs, C, H = pr.head(data, cut, top, start)
    jobs = list(chunks(C))

    def process(job):
        i, j, k, entries = job
        dst = file(path, i, j, k)
        src = dst.with_suffix(".in")
        with src.open("w") as f:
            pr.make(f, bs, data[2][i], data[2][j], entries, start)
        with dst.open("w") as f, src.open() as inp:
            subprocess.run([binary], stdin=inp, stdout=f, check=True)
        return i, j, k, len(entries)

    print("begin", len(jobs), "jobs", flush=True)
    with concurrent.futures.ThreadPoolExecutor(threads) as pool:
        for fut in concurrent.futures.as_completed([pool.submit(process, x) for x in jobs]):
            print("finished", *fut.result(), "elapsed", int(perf_counter() - t0), "s", flush=True)
    print("completed", len(jobs), "jobs", flush=True)


def matrices(path, bs, C, t, start=28):
    files = {}
    for i, j, k, _ in chunks(C):
        f = file(path, i, j, k).open()
        files.setdefault((i, j), []).append(f)
    for p in range(bs[0] + 1):
        for q, b in enumerate(bs[: p + 1]):
            if b < p:
                break
            if (p + q) % 2 or p + q < start:
                continue
            groups = [pr.labels(p, q, w) for w in t]
            if not any(groups):
                continue
            ends = [0]
            for g in groups:
                ends.append(ends[-1] + len(g))
            h = ends[-1]
            A = [[0] * h for _ in range(h)]
            for (i, j), parts in files.items():
                r, s = len(groups[i]), len(groups[j])
                if not r * s:
                    continue
                V = [0] * (r * s)
                for f in parts:
                    a, c, *terms = f.readline().split()
                    assert int(a) == p and int(c) == q and len(terms) == r * s
                    V = [x + int(y, 16) for x, y in zip(V, terms)]
                for a in range(r):
                    for c in range(s):
                        ia = ends[i] + a
                        jc = ends[j] + c
                        if ia <= jc:
                            # Twice the symmetric part, to remove arbitrary
                            # transpositions within an equal-distance block.
                            v = V[s * a + c] + (V[s * c + a] if i == j else V[s * a + c])
                            A[ia][jc] = A[jc][ia] = v
            yield p, q, groups, A
    for parts in files.values():
        for f in parts:
            assert f.read().strip() == "end"
            f.close()


if __name__ == "__main__":
    run(pr.read(sys.argv[1]), sys.argv[2], Path(sys.argv[3]), *map(int, sys.argv[4:]))
