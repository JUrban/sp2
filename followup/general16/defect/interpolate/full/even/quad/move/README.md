# Explicit thresholds for changing the contacts

**[Five-page paper](motion.pdf)** · [Source](motion.tex) · [Plan](plan.md) · [Exact checks](check.py) · [Log](check.log) · [Matrix kernel](../quad.pdf)

Start with any nonempty reference packing of unit balls in sixteen dimensions with all squared separations even and 4320 contacts at each site. A placement must keep all distinct sites at least two apart. The displacement of a site can be arbitrarily large.

* If the **change of every contact vector** has length at most $2(\sqrt{1+3\kappa}-1)/3$ with $\kappa=41/216$, then the placement cannot increase the upper uniform density. This allows $0.1685164$. Equality along a sequence of balls forces mean-square agreement of the contact vectors with one rotation for each ball.
* Under periodic motion, allowing the periods to deform after polar alignment, the threshold is $41/216$. Equality requires a rigid motion.
* Both thresholds include the endpoints. These results strengthen the [previous thresholds](../../../../../../korn/README.md) of $0.10$ and $0.125$ respectively. No claim is made that the new thresholds are optimal.

Section 2 gives the design argument and uses the matching moments to construct paths. The fourth-moment estimate in Section 4 keeps the conditional variance term small when the mean displacement is close to its largest possible value. The proof uses the [new matrix comparison](../README.md) with all contacts counted uniformly, and the original modular function to bound the initial density. It needs no classification of the reference. The hypothesis on the labeling remains a restriction.

Run the arithmetic check in this directory with assertions enabled.

~~~sh
set -eo pipefail
python -ISB check.py | diff -u check.log -
~~~

It uses only the Python standard library. The arithmetic includes the seven harmonic coefficients, the moment comparison giving a long projection in every direction, the endpoint thresholds and the cubic inequality used in the fourth-moment argument. The real-variable proof is in the paper.
