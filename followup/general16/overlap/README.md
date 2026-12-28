# A density bound using shared neighbors and overlapping pairs

[Trace lemma](../trace/criterion.md) · [Overlap lemma](../diamond/README.md) · [Input](claim.json) · [Previous unrestricted bound](../trace/README.md)

**The unrestricted upper density bound is**
\[
  \frac{2315077173392983873097483702}{103220703139933627736689424475}
   <0.022428418940864
\]
for arbitrary packings in dimension sixteen. At separation two a disjoint allocation inside radius $\sqrt3$ gives more than 10.4925051518822 volume per center. The targets are $\pi^8/(16\cdot8!)$ and 16.

Use the [unrestricted criterion](../../solo16/universal/criterion.md) with $T=1.61$, $a=.016$, $e=.025$ and the second row of the [trace bound](../trace/criterion.md). The [constant checks](../trace/check.log) passed. Add the [four-point correction](../diamond/README.md) with $C=540$, $\gamma=211475858/10^{15}$ and
\[
 f(r)=(1-((r-1)/.0045)^6)_+,\qquad
 h(r)=\left(1-\frac{r-1}{T-1}\right)_+ f(r).
\]
Its nonnegative sum only uses the angular inequality for the weighted neighbor sets. The trace bound is a separate estimate for the long-edge shares. See the [earlier verification notes](../diamond/verification.md) for how to include both the overlap term and the credit on a long edge.

The input has SHA-256 digest `ba07ac43c276592e10e68488bf7d3be4d57804e5d9e3eb15b863a5ec2ca5caa7`. The [interval check](verify.log) passed. The local upper bound before radial comparison is 0.022428498842159. The [separate integer replay](crosscheck.log) also passed. These are research drafts awaiting external review.

The two replacements from the [radial comparison](../radial/README.md) passed their [rational sign tests](checkrad.log) and [independent ball arithmetic](cross.log). A nonzero share still requires $d<4+2e$ since $E\le e$. The second replacement uses the [finite volume argument](../volume/README.md).

## Reproduction

Use the [verifier dependencies](../../solo16/universal/README.md). From this directory run

~~~sh
python -B ../trace/check.py
(
    cd ../diamond
    python -B table.py /tmp/diam-test.json
    cmp /tmp/diam-test.json table.json
    python -B check.py
)
(
    cd ../../solo16/universal
    python -B verify.py --jobs 4 ../../general16/overlap/claim.json
    python -B crosscheck.py --jobs 4 ../../general16/overlap/claim.json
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


## Rejected input

The [failed search](rejected.log) had SHA-256 digest `2f9fcefcd0d904cad4e47e7e1638ce20c7274805fca8b25de8a9d3f85df6eaac`. At the short-triangle coordinates $x=y=1$, $z=.99163818359375$ of the integer verifier, the largest squared distance parameter is $(1+(\sqrt{1.61}-1)(1-z))^2$, about 1.00450133. The expression was positive. Re-optimization explicitly sampled the support boundary $1.0045$.
To collect a standalone archive from a repository checkout run `python -B bundle.py /tmp/d16-overlap.zip`. This copies the files from the local HEAD and includes the pinned C verifier with its license.
A fresh extraction of the archive built from `4576a82` passed the [primary proof](replay/primary.log) on four workers, the [integer proof](replay/secondary.log) on six workers, and the [trace, table and radial checks](replay/rest.log) with no project entries in `PYTHONPATH`. The regenerated table was identical. This run used the same local toolchain as the original checks.
