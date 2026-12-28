# Numerical discovery

The proof reads only the resulting integers. To reproduce the search, work in this directory with NumPy 2, SciPy, python-flint and the neighboring source directories.

~~~sh
export PYTHONPATH=../..:../../last/search:../../symmetric/search
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B fit26.py
python -B findtilt.py 0
python -B findtilt.py 1
python -B discrete.py
~~~

These commands found the pair tests. The first uses exact elimination after a numerical search on each small subspace. The other three use integrality of the final pair counts, so the two functions can tolerate small sign errors. A fresh run reproduced all three JSON files here.

## Three-point tests

[mult.py](mult.py) combines the symmetry reduction for an equal-length group of blocks with ordinary products across different lengths. The resulting orthogonal maps operate in the [same Douglas–Rachford iteration](../../symmetric/search/powdr.py) as for four equal blocks. The first stage uses scales 70 and 170. The [restart](restart.py) changes scales using the two projections separately. A [linear program](faudit.py) then enforces the identities for exactly 4096 words, with a price on exceptional edges. Finally [savefast.py](savefast.py) transforms the test matrices to the basis of the proof and rounds the factors of their positive parts. Different numerical versions may need different iteration counts. The following commands illustrate the 1348 case.

~~~sh
python -B mult.py 1348 70 170 1051
python -B restart.py 1348 75 250 1.86 part1348 stage2 1021
python -B savefast.py 1348 stage2 candidate 1.99
python -B ../mixed.py candidate.json.xz
python -B ../independent.py candidate.json.xz
~~~

Here are the snapshot positions used in discovery, given as iteration counts starting at one. Some were taken before the end of longer runs. The last column links the original numerical output. The smaller three files used a different compression setting in the export. For 2266 the numerical program asked for price at mean degree 0.60, and the final check gives a considerably smaller bound.

| Lengths | First count | Restart scales | Relaxation | Second count | Price target | Log |
|---|---:|---|---:|---:|---:|---|
| 1348 | 1051 | 75, 250 | 1.86 | 1021 | 1.99 | [Final fit](y1348.log) |
| 1447 | 1650 | 75, 250 | 1.87 | 541 | 1.99 | [Final fit](w14.log) |
| 2248 | 1650 | 75, 250 | 1.87 | 541 | 1.99 | [Final fit](w22.log) |
| 2266 | 1261 | 120, 1200 | 1.85 | 2971 | 0.60 | [Final fit](w26.log) |
| 2446 | 1501 | 75, 250 | 1.86 | 541 | 1.99 | [Final fit](z2446.log) |
| 3445 | 1201 | 75, 250 | 1.86 | 751 | 1.99 | [Final fit](e3445.log) |

The search script can decline to export an insufficient approximation. For a test with an especially small margin, continue iterating before attempting the linear program. The matrices in the committed files were checked with two integer implementations. The floating-point search and solver output are unnecessary to verify any claim.
