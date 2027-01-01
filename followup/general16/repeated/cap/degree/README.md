# Large opposite caps in dimension sixteen

**[Seven-page draft](six.pdf) · [LaTeX](six.tex) · [New inequalities](check.py) · [Log](check.log) · [Comparison](laws.py) · [Log](laws.log) · [Research notes](plan.md)**

For unit balls require that every distinct squared distance be four or lie in $[6,8],[10,12],[14,16],\ldots$. The new result gives the sharp upper uniform number density $1/16$ if **either** of two tests passes at each center. A contact sphere consists of neighbors touching that center. The choice of test is local.

1. For each member look at the others at squared distance at least fourteen from it. These cannot include six mutually touching members. The [earlier criterion](../../../defect/interpolate/full/even/quad/reverse/README.md) used five. Alternatively one need only exclude the closed interval $[14,8+2\sqrt{28/3}]$ for squared distances within these spheres.
2. Take all products between the contact vectors of length two. Require their nonzero fractional parts to belong to $(0,2/3]$, with no integral sum of one through fourteen terms, allowing repetitions. For example, take any one value of denominator greater than fourteen in that interval. One may also take a whole interval missing rationals of denominator at most fourteen, with no arithmetic assumption. The restrictions on fractional parts concern only the given sphere.

The second test allows even saturated caps of size eight. Theorem 2 gives a broader result allowing some configurations that fail both tests. At periodic equality every squared distance is even. The band hypothesis alone and the unrestricted packing problem remain open.

## Why this can work

The eight-member case forces a sum relation on nine vectors. In the second test, the relation makes every product of those nine vectors with any vector in the star integral. Apply an odd polynomial with nonnegative zonal coefficients on the subset of vectors having any nonintegral product. Across a mixed pair the unmarked end can pay a higher price because it cannot have eight long chords. We then use a [lower bound for the reversed modular kernel](../../../defect/interpolate/full/even/quad/reverse/split/README.md) to cover the remaining terms, counting how many contact spheres can contain each chord.

For the product set $2,1,11/20,0,-1,-2,-3$ the angular argument alone proves at most 4320 directions. The [4380 law](band4380.json) passes the projection tests at all degrees through two fixed directions. The [4330 law](band4330.json) passes those tests and all squares of pair sums through total endpoint degree sixteen. Both pass the [elementary capacity checks](../../../angular/four/conditional.py) specified on page seven. Yet conditional on a chord of product $11/20$ their expected number of long chords at the first end exceeds seven. In an actual code that end cannot have eight. This gives a linear inequality on the triple counts and a further marked argument that works for every realization on that product set. These are formal moment tables, not codes.

## Replay

From this directory with standard Python 3.10+ and assertions enabled, preserving the relative path to [angular/four](../../../angular/four/README.md), run

~~~sh
python3 -ISB check.py | diff -u check.log -
python3 -ISB laws.py | diff -u laws.log -
~~~

The three earlier numerical checks used in the proof are included in [replay.sh](replay.sh). For them use Python with python-flint. The script rechecks the angular and arithmetic files as well. The analytic proofs still require mathematical review.

For optional search use the numerical dependencies in angular/four. The programs use the following settings. From there, after compiling the panel library from pack.cpp and panels.cpp, set PACK to its full path and run with one BLAS thread.

~~~sh
export HEIGHT=2 TOL=1e-8 PIVOT=1e-12
MAXIT=66 SAVE=/tmp/trial4380 python3 allow.py 147 4380 12
ROOM=0.998 TOTAL=16 EXTRA=16 MARGIN=0.25 REFINE=2 MAXIT=82 SAVE=/tmp/trial4330 python3 allow.py 147 4330 12
~~~

Transfer using rounds.py and test using laws.py. The tightened inequality margin in the second search helps after rounding. An earlier numerical search passed the polynomial tests but failed six of the elementary cell tests at three anchors. The new input passes all of them. Search settings can affect the numerical output. The proof uses only the stored rational data.
