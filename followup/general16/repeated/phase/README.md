# Four-site phase averages

[Paper](phase.pdf) · [LaTeX](phase.tex) · [Finite examples](check.py) · [Output](check.log) · [Original plan](plan.md)

Average $\cos(2\pi t(x-x')\cdot(y-y'))$ over four independent sites in a growing ball of a separated set in dimension $d$. For positive $t$ the average $\Gamma$ is nonnegative, and if the number density tends to $\rho$, then $\rho^2\limsup\Gamma\le t^d$. The proof uses two smooth cutoffs and the Euclidean Fourier transform. There is also a stronger operator norm test.

* In dimension sixteen with $t=1/2$, a limsup at least $1/256$ gives the sharp Barnes–Wall bound.
* For periodic sets in any dimension the limit exists, and equality holds exactly when $t^{-1}L^*\subseteq L$ for the **full** period lattice $L$. If equality fails there is a relative gap of at least $1/(2n^2)$ where $n$ counts sites per full period cell. For each odd $n$ the gap is attained.
* For periodic unit balls in dimension sixteen the [embedding theorem](../embedding/README.md) shows that equality at $t=1/2$ itself implies the sharp bound, with discrete possible densities.

The phase condition need not hold for a dense packing, and an arbitrarily small dilation can take the limiting average to zero.

Run `python -ISB check.py | diff -u check.log -` here. For 9,426 examples the direct cyclic average and the formula with the full period group agree exactly. Cyclotomic arithmetic matters, since even for rational data the cosines need not average to a rational number. This test checks examples, with a proof for all dimensions in the paper.
