# How can the reciprocal shells interact?

December 31, 02:24 UTC. Start with a periodic packing with $N$ sites
per cell, reciprocal lattice $L^*$, amplitudes
$a_k=N^{-1}\sum_x \exp(2\pi i k\cdot x)$ and intensities $m_k=|a_k|^2$.
The sum of intensities in a region is a weighted count. Lattices give
ones at reciprocal sites, but here the weights can be arbitrarily
small. A formal distribution of pair distances gives a second distribution
of frequencies. It is missing a joint consistency test.

## From inertia to the phase Gram matrix

An initial experiment concerned sign-changing Fourier weights. For a
real multiplier $g$ of compact support one has
$$
 \rho (\int g)^2\le |\{g>0\}|
   \left(g^\vee(0)^2+\langle \sum_{y\ne x}|g^\vee(x-y)|^2\rangle_x\right)
$$
if $\int g>0$, with sufficient regularity. At each Bloch parameter take
the multiplier restricted to the sites. It has at most as many positive
eigenvalues as there are positive frequencies. Average and use Cauchy.
One background reference is [Ihringer's comparison for finite graphs](https://www.ihringer.org/papers/disc_ratio_inertia_v04.pdf).
For $g\ge0$ this is ordinary positivity and Cauchy. Negative weights need
off-diagonal interactions. It is helpful to focus on the matrix of
characters of the frequencies before taking its trace.

## A sharp angular rule for the first reciprocal sphere

Fix a squared radius $s>0$. Choose a polynomial $P$ positive definite on
the unit sphere with constant Gegenbauer coefficient one. Use the
matrix $B_{kl}=\bar a_k a_l a_{k-l}$ for $|k|^2=|l|^2=s$. This is a
Gram matrix, it dominates the rank-one matrix $m m^\top$, and its
diagonal entries are $m_k$. Thus for $M=\sum_{|k|^2=s}m_k$,
$$
 M^2\le \sum_{k,l} B_{kl} P(1-|k-l|^2/(2s)).
$$
The sum is real even when phases matter. Vanishing of $P$ on every
allowed nonzero difference shell leaves $M\le P(1)$ without any sign
requirement on the off-diagonal entries of $B$.

* On the Barnes–Wall shells $s=2$ and squared frequencies limited
  to integers 2 through 8 in this range, the degree seven polynomial
  with seven simple zeros gives exactly 4320. This needs only Fourier
  information through eight, and neither a packing nor the lattice theorem.
* In the recent [numerical fit](../tapered/README.md) the first six
  important frequency peaks have squared radii close to $2.224438$,
  $3.518950$, $4.379947$, $5.519036$, $6.909265$ and $8.335134$.
  If they were exact and exhaustive through four times the first,
  they would permit only less than 4869 on the first sphere, against 7384 in the fit.
  Adding also the antipodal difference gives less than 5526. Both
  inequalities follow in [angular.py](angular.py) by fixing the
  positive degrees, solving for the coefficients by the vanishing
  condition with constant one, and checking positivity and the sum.
  This is a comparison with an idealization. A sampled dual is neither an
  exact pair distribution nor a proof that an optimum needs such peaks.

To pass to thick shells we have to control the signed sum, including
the contributions of differences very close to zero. A termwise absolute
bound on the entries by Cauchy or by one scales badly with the period.
Use separation, spatial averages of the filtered fields, or positivity of
additional matrices. Try to make the price depend only on intensities.
