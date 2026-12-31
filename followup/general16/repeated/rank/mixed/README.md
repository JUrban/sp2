# All odd factors with two binary generators

[Research draft](mixedrank.pdf) · [LaTeX](mixedrank.tex) · [Two-primary version](../README.md) · [Derivation](plan.md) · [Uniform checkerboard count](run.md)

## Result

Let $L$ be even unimodular of rank sixteen. Take any $y$ with rational coordinates in a basis of $L$, and any positive odd integer $m$. Put centers at any subset of $(L+\mathbb Z y)/m$ with minimum separation two. Suppose the squared distances between distinct centers are four or belong to $[6,8],[10,12],[14,16],\ldots$.

The unit ball density is at most $\pi^8/(16\cdot8!)$. A single squared distance that is nonintegral gives at most $15999/16000$ of this bound. The same assertions hold for the other choice of bands $[4,6],[8,10],[12,14],\ldots$.

More generally, centers may be in any translate of the dual of an even lattice $K$ with an even unimodular extension, provided the two-primary part of $K^*/K$ needs at most two generators. The odd part can have any rank and order allowed by the lattice. These results cover a class of grids. The sign rule and the general packing problem remain open beyond the proved cases.

## What changes in mixed orders

* **Sections 2 and 3.** A pair of heavy labels can now conflict through the odd part alone. Both labels must have the same particular binary projection. The half-frequency character table on that projection bounds their total effect. A single even unimodular lattice still contains mass above 12.76 in units where Barnes–Wall has mass 16.
* **Sections 4 through 6.** The product estimates outside that lattice have two different caps. Weight the character matrices on both sides. The exceptional part has small norm on itself, so the resulting bound improves on using the larger cap. A second harmonic, a root diagram count at orders three and six, and a weighted count of unpaired root steps close the comparison.
* **Section 7.** Even one point $y$ outside $D_{16}^+/2$ satisfying the common sign condition against all sites of a two-separated subset of $D_{16}^+$ forces that subset to have at most five-sixths of the target density. The point can have infinite order. No other sites outside that lattice are needed.
* **Sections 8 and 9.** An index-two neighbor inherits a nontrivial test even if the order drops. Bounds on two such directions, together with the preceding estimates, exclude mass 15.999 as soon as a squared distance has denominator divisible by four. For all other denominators use the [mixed band theorem](../../mixed/twice/finish/README.md).

## Verification

Run the following from this directory with Python 3.10 or later and assertions enabled.

~~~sh
python3 -ISB layers.py | diff -u layers.log -
python3 -ISB comparison.py | diff -u comparison.log -
python3 -ISB audit.py | diff -u audit.log -
~~~

The three scripts use the standard library. The first enumerates the 511 deletion sets on the extended diagram and counts roots. The second uses a sine polynomial, bounds the integral error from derivative jumps, and tests 2,840 rational intervals. The third uses a cosine polynomial and a Lipschitz bound, and verifies the final comparison again by adaptive subdivision. It replaces the two-direction term above $128/9$ by the weaker bound $e+1/(2(F-64/7))$, using the larger of the two odd masses. Thus the narrowest parts of the comparison can be checked in two ways. These arithmetic checks leave mathematical reductions for human review.

Run `bash check.sh` for all 77 comparisons, including the earlier checks and a few overlapping results. These additionally need NumPy.
