# Density test with the cubic trace inequality

[Local lemma](criterion.md) · [Input](claim.json) · [Previous unrestricted bound](../varying/README.md)

**The unrestricted upper density bound is**
\[
  \frac{926025990759572127449484799}{41287072942473522724577668770}
   <0.022428957171409
\]
for arbitrary packings in dimension sixteen. At separation two a disjoint allocation inside radius $\sqrt3$ gives more than 10.4922534912465 volume per center. The targets are $\pi^8/(16\cdot8!)$ and 16.

Use the [unrestricted criterion](../../solo16/universal/criterion.md) with $T=1.61$, $a=.016$, $e=.025$ and the second row of the [trace bound](criterion.md). The [constant checks](check.log) passed. The input has SHA-256 digest `91e29a83e86b2bb201e317edb41962dc77aa33edffa0b39946cef5535a19d767`. The [interval check](verify.log) passed. The local upper bound before radial comparison is 0.022429037425370. The [separate integer replay](crosscheck.log) also passed. These are research drafts awaiting external review.

The two replacements from the [radial comparison](../radial/README.md) passed their [rational sign tests](checkrad.log) and [independent ball arithmetic](cross.log). A nonzero share still requires $d<4+2e$ since $E\le e$. The second replacement uses the [finite volume argument](../volume/README.md).

## Reproduction

Use the [verifier dependencies](../../solo16/universal/README.md). From this directory run

~~~sh
python -B check.py
(
    cd ../../solo16/universal
    python -B verify.py --jobs 5 ../../general16/trace/claim.json
    python -B crosscheck.py --jobs 6 ../../general16/trace/claim.json
)
python -B ../radial/check.py .
python -B ../radial/cross.py .
~~~

The integer cross-check can also run with one worker. For the parallel run each worker starts with the same boxes and repeats the subdivision through levels zero to eleven. The subdivision above this cut is determined by the integer data in each node and is independent of the worker number. At depth twelve the nodes are numbered from zero in traversal order. A worker is responsible for a subtree if the root number modulo the worker count is the index of the worker. There are at most $512\cdot2^{12}$ such roots. The driver requires all workers to pass and report the same total number of roots.

## Numerical inputs

The final sampled problem is [stored here](fit.npz). The numerical [search patch](fit.patch) applies to the [original search](../../solo16/universal/search/). The [repeat run](repeat.log) reproduced the local input byte for byte. Optional commands for rerunning the numerical step and comparing the radial inputs follow.

~~~sh
bash repeat.sh
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 TARGET=. python -B ../radial/search.py trial
cmp trial-z.json z.json
cmp trial-finite.json finite.json
python -B ../radial/round_bounds.py .
~~~
