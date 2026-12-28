# An unrestricted bound using both sides of the right angle

[Weighted trace lemma](criterion.md) · [Overlap lemma](../diamond/README.md) · [Input](claim.json) · [Previous unrestricted bound](../overlap/README.md)

**The unrestricted upper density bound is**
\[
  \frac{1543379222455306696868543764}{68813760717989879482273658625}
   <0.022428351631302
\]
for arbitrary packings in dimension sixteen. At separation two a disjoint allocation inside radius $\sqrt3$ gives more than 10.4925366418023 volume per center. The targets are $\pi^8/(16\cdot8!)$ and 16.

Use the [unrestricted criterion](../../solo16/universal/criterion.md) with $T=1.61$, $a=.016$, $e=.025$ and the [new trace bound](criterion.md) with $K=23.3$. The [constant checks](check.log) passed. Add the [four-point correction](../diamond/README.md) with $C=540$, $\gamma=210537467/10^{15}$ and
\[
 f(r)=(1-((r-1)/.0045)^6)_+,\qquad
 h(r)=\left(1-\frac{r-1}{T-1}\right)_+ f(r).
\]
Its nonnegative sum only uses the angular inequality for the weighted neighbor sets. The trace bound is a separate estimate for the long-edge shares. See the [earlier verification notes](../diamond/verification.md) for how to include both the overlap term and the credit on a long edge.

The input has SHA-256 digest `a05af2fc39ead65feeb05539b95a7535a15cbc4bd2750a8ca08bb22faf678005`. The [interval check](verify.log) passed. The local upper bound before radial comparison is 0.022428431571661. The [separate integer replay](crosscheck.log) also passed. These are research drafts awaiting external review.

The two replacements from the [radial comparison](../radial/README.md) passed their [rational sign tests](checkrad.log) and [independent ball arithmetic](cross.log). A nonzero share still requires $d<4+2e$ since $E\le e$. The second replacement uses the [finite volume argument](../volume/README.md).

## Reproduction

Use the [verifier dependencies](../../solo16/universal/README.md). From this directory run

~~~sh
python -B check.py
python -B ../trace/check.py
python -B ../varying/check.py
(
    cd ../diamond
    python -B table.py /tmp/diam-test.json
    cmp /tmp/diam-test.json table.json
    python -B check.py
)
(
    cd ../../solo16/universal
    python -B verify.py --jobs 4 ../../general16/flat/claim.json
    python -B crosscheck.py --jobs 4 ../../general16/flat/claim.json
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

## Portable copy

Run `python -B ../overlap/bundle.py /tmp/d16-flat.zip flat` to collect the proof and replay dependencies from a local commit. The builder includes the pinned C verifier with its license. For a minimal replay the samples, search and numerical exports are optional.
A clean extraction of the archive at `dd5b74c` passed both full runs, the fraction comparisons, the table comparison and both radial checks without project paths in the Python search path. See the [primary](replay/primary.log), [integer](replay/secondary.log) and [other checks](replay/rest.log) transcripts. This was an internal test on the original machine.
