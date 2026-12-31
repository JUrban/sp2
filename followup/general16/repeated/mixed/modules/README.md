# Odd denominators of squared distances

[Nine-page proof](modules.pdf) · [LaTeX](modules.tex) · [working notes](plan.md)

## Result

Let the sites in dimension sixteen have mutual distances at least two. Suppose one **odd** positive integer $m$ makes $md$ integral for every squared distance $d$. Suppose also that one of the following restrictions holds throughout.

* All squared distances lie in $\{4\}\cup[6,8]\cup[10,12]\cup\ldots$.
* All squared distances lie in $[4,6]\cup[8,10]\cup[12,14]\cup\ldots$.

Theorem 1 gives upper uniform number density at most $1/16$, attained by Barnes–Wall. One fractional squared distance forces the upper bound down to at most $15999/16000$ of this. The corresponding sharp ball density is $\pi^8/(16\cdot8!)$. No repetition or rank hypothesis is required.

This includes composite denominators with repeated prime factors. An earlier [odd scaling paper](../../oddall/odd.pdf) assumed an odd denominator already for the **half-squared** distances. The [prime paper](../field/prime.pdf) treated the present condition for $m$ prime. The even-denominator problem for squared distances and the unrestricted packing problem remain open.

## Why the reduction works

An extension of the field step alone fails. On the cyclic group of order nine with quadratic form $x^2/9$, the four labels $0,1,2,3$ have only distances $0,1/9,4/9$. This beats the square root of the group order while missing ratio $-1$.

* Lemma 3 counts the odd labels at **one binary projection** in nested sets according to the number of linear constraints. It retains the common part of the row where every one of those labels has integral squared distances. This step works equally well on the second and third applications on smaller parts of the row.
* If that common part is nonempty, translating by one of its labels makes all the exterior labels in question singular. Lemma 4 then bounds their number by $(1+\sqrt3)/2$ times the square root of the group order, by using the even and odd parts of the indicator separately. Index nine needs one further reduction.
* Lemma 5 shows that at determinant twelve a two-separated subset of an even lattice of rank sixteen can occupy at most a sixth of its sites. This sharpens the finite comparison outside the two unimodular grids.

The proof uses the [phase estimates](../rectangles.pdf), [saturated determinant and grid bounds](../planes/planes.pdf), [prime reduction](../field/prime.pdf), [field ratio bound](../field/ratios.pdf), [ternary root table](../../three/thirds.pdf), [large integer subset theorem](../../anchor/large.pdf), [real anchor argument](../../anchor/anchor.pdf) and [integer theorem](../../odd/integer/integer.pdf). The working notes preserve preliminary estimates, some superseded in the paper.

## Checks

From this directory with Python 3, using only the standard library, run

~~~sh
set -eo pipefail
python -ISB bands.py | diff -u bands.log -
python -ISB fixed.py | diff -u fixed.log -
python -ISB singular.py | diff -u singular.log -
~~~

* [bands.py](bands.py) checks determinant twelve, the grid arithmetic, 182 parameter intervals, the empty intersection and infinite ranges, and 2,002 individual index comparisons. There are 18 remaining cases. Sixteen use 40 intervals including parents, and two use a common argument at index nine.
* [fixed.py](fixed.py) repeats the determinant elimination with a wider range of layer indices, 6,324 mesh intervals of width $1/100$ and separate checks at five. Its evaluation of the determinant bound follows the alternative checker in the field directory.
* [singular.py](singular.py) enumerates examples of singular subsets in the half-interval by exact clique search. This is a separate consistency check. The maximum sizes in the three models at index nine are 8, 4 and 8.

The finite checks certify arithmetic and small examples. The mathematical reduction is a research draft for review.
