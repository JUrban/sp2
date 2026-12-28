# A gap among the squared frequencies of a separated set

[Research draft](gap.pdf) · [LaTeX](gap.tex) · [First plan](plan.md) · [Next question](../uniform/plan.md)

Let $X$ have a uniform positive separation in Euclidean space and take the distributional support of the Fourier transform of its counting measure. Consider the limit points modulo two of the squared norms in this support, as the frequency norm tends to infinity.

* **Dichotomy in every dimension.** Either these limit points fill the whole circle or they form a finite rational set. In the latter case $X$ is a finite disjoint union of translates of full-rank lattices having rational Gram matrices. Each actual residue then recurs at infinity. A common period lattice need not exist.
* **Sharp density in dimension sixteen.** For unit balls, exclusion of the squared frequency intervals $[2k+31/30,2k+59/30]$ at all sufficiently large $k$ implies periodicity, even squared distances, constant contact count and the sharp upper density bound $\pi^8/(16\cdot8!)$.
* **Any starting point.** For each prescribed $K$ there exists $K'\ge K$ such that exclusion of $[2k+33/32,2k+63/32]$ for $K\le k\le K'$ gives the same density bound. The proof gives no explicit terminal index. It uses the [alternating intervals](../intervals/intervals.pdf) and [local stability](../aperture/aperture.pdf) papers. The endpoint margins here differ from the infinite test to allow compactness.

The proof is for counting measures of separated sets. A gap in radial averages alone, or in one translation-averaged diffraction measure, is a different hypothesis. The unrestricted 16D problem remains open.

## Arithmetic checks

Run from this directory using ordinary Python 3.

~~~sh
python -B orbits.py | diff - orbits.log
python -B independent.py | diff - independent.log
~~~

The [first check](orbits.py) follows the trigonometric minorant and prime product test in the paper. The [second check](independent.py) uses the minorant only to rule out primes at least 41. It takes advantage of translates of cyclic subsets of the orbit. By Chinese remaindering one can hold all but one prime power fixed. As that component varies, its contribution is a unit multiple of its set of unit squares, divided by the prime power.

* At an odd prime power $p^m$ with $m\ge2$, squaring $1+kp^{m-1}$ gives all $p$ translates by steps of $1/p$. At $2^m$ with $m\ge5$, the unit squares contain all residues $1\bmod 8$, including the four translates by steps of $1/4$. For the lifting argument, adding $2^{m-1}$ to an odd square root toggles the bit at $2^m$ in its square when $m\ge3$.
* For each prime from 11 to 37 every rotated orbit has largest gap at most $5/13$ by direct counting. In all these cases the gap is less than $10/24$, so the orbit meets $[13/24,23/24]$.
* The remaining denominators all divide $1680=16\cdot3\cdot5\cdot7$. Unit reduction onto each divisor is surjective, so the second check runs through the 839 residues strictly in the second half of this single modulus. Both checks give exactly the same ten exceptions to the narrower interval. The two residues $31/60$ and $59/60$ attain the limiting margin $1/60$.

This verifies the arithmetic step only. The proof as a whole is a research draft awaiting independent mathematical review.
