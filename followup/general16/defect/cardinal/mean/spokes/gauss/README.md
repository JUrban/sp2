# Can an ordinary Gaussian pay for pairs in the forbidden bands?

**[Five-page test for arbitrary packings](price.pdf)** · **[Five-page comparison near the references](gauss.pdf)** · [Initial plan](plan.md)

## A partial answer

Take minimum separation two in dimension sixteen. Count with the Gaussian $g_t(x)=16t^{-8}\exp(-\pi |x|^2/t)$ at every occupied site, including that site itself. Compare to the count at a site of Barnes–Wall. A sufficient condition for the sharp upper density $\pi^8/(16\cdot8!)$ is as follows.

* Choose a single $t\ge1$. At every site, allow a fixed small **positive** excess over the reference value.
* For every pair in the finite set of exceptional distance bands of the [modular estimate](../../../../../../solo16/modular.pdf), ask that at **one** of its endpoints the count be below the reference by at least $A t e^{-2\pi t}$. A single site can cover arbitrarily many such pairs. The constant $A$ is independent of $t$.
* It suffices to truncate all counts at some finite distance depending on $t$, retaining the full infinite reference value on the right.

The constants are existential. There is also a version with one smooth strictly positive radial weight, equal to a Gaussian off the exceptional bands and differing from it by an exponentially small correction inside. **There is no proof that every packing passes these tests.** Theorems 2 and 4 give density inequalities with remainders for arbitrary packings. They include deviations from every nearby periodic even equality pattern and have no boundary term on a torus.

## Why the exponential rate?

The first reciprocal contribution for Barnes–Wall is $4320 e^{-2\pi t}$. On fixed disjoint spectral windows about each squared frequency $2,3,\ldots$, take just the tangent to the exponential. Subtract these terms. The remaining Fourier multiplier is nonnegative and vanishes on the nonzero spectrum of the reference. The inverse transforms of the subtracted terms, divided by $t e^{-2\pi t}$, are bounded in Schwartz space uniformly in $t$. The overlap estimate in Section 6 of the modular proof now controls the cost relative to how far the actual packing is locally from a reference. Use stability on the packing left after deleting a set meeting all exceptional pairs.

## A local theorem for every fixed Gaussian scale

In [the comparison paper](gauss.pdf), for **every** $a>0$, the sum of $\exp(-a|x|^2)$ at a marked site is a strict local maximum modulo isometries on complete balls of radius at least eight in any periodic even equality pattern. A single bound on distortion works for all those radii including infinity. Arbitrary omissions are permitted, with nominal placements still required on omitted labels. A finite-patch estimate without labeling bounds the cost of distant failed tests by a Gaussian tail. This is what permits the fixed positive excess in the first paper.

* The [contact forces](../README.md) control every shell to first order. Two steps of the transfer applied **inside** a finite ball fix the motion through squared radius six. Larger shells use inward cones. A mixed moment argument for these cones has a negative value at six and a positive value at eight. The distinction matters.
* Moving a distant point toward the marked center entails a price at a closer site of much greater weight. For large motions use [a simplex](../drift/drift.pdf). Normalize by the total weighted displacement and take limits. The gains and losses at infinity cannot hide a nonzero infinitesimal motion near the center.
* The unlabeled version uses finite matching in [Proposition 6](../drift/slack.pdf). The statement for complete balls assumes only small distortion and a packing on the retained labels.

## Checks and review

The proofs are analytic. The supplementary scripts below use Python 3.10+ without disabling assertions and need only the standard library. Run from here in Bash.

~~~sh
set -eo pipefail
python -ISB moments.py | diff -u moments.log -
(cd .. && python -ISB lines.py | diff -u lines.log -)
~~~

The [moment check](moments.py) uses rational arithmetic at both inner radii and for the explicit cone beyond radius 100. The force identities can be checked in the [parent script](../lines.py). The proofs including all dependencies are research drafts awaiting independent review.
