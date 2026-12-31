# Can we keep the angular test when the spectral peaks have width?

31 December, 03:06 UTC. In the [reciprocal sphere calculation](../frequency.pdf), the first six rounded peaks of the [sampled model](../spectrum.log) as exact spheres allow only 4869. What about the two dominant nodes at each of those peaks? A signed angular linear program on the twelve nodes, still treating the first radius as exact in the angle formula, gives 12937. A near-coincidence can hide enormous triple products of opposite signs. The signed angular test by itself does not control their size. This is a numerical observation in a simplified model.

Here is a proposed remedy. Use **spatial** expectation on a period torus, and write $F=\sum_{k\in S}\bar a_k\chi_k$ for a group of frequencies near squared radius $q$, with $S=-S$. Put
$$
 M=\sum_S m_k=\int F^2,\qquad J=\int F^3/M,\qquad H=\|F^2\|_2/M.
$$
Write $c$ for the Fourier coefficients of $F^2$. The angular polynomial $P$ with constant coefficient one gives, with a radial correction to be estimated,
$$
 M^2\le P(1)M+\sum_{0<|k|^2\le4\max_{l\in S}|l|^2}P(1-|k|^2/(2q))a_k c_k .
$$
Estimate the sum by Cauchy with $\sum|c_k|^2=M^2 H^2$. Optimizing the coefficients calls for $H$ **at least** about 35 for the twelve-node idealization, 19 for the full sampled data, before radial correction. Two refinements matter.

* $\sum a_k c_k$ on $S$ is $MJ$. One may translate the polynomial there in the Cauchy bound. Also $\sum |k|^2 |c_k|^2=(4q/3)M^2H^2$ for a single sphere, by integration by parts. Concentration of the required coefficients towards the outer frequencies must be paid for by more weight at smaller frequencies.
* Seek physical envelopes on $F$ with small $L^2$ error. If $F\le U+|R|$, $F\ge -L-|D|$ and $|F|\le B$, then
  $$
  MH^2\le (U-L)J+UL+H((B+L)\|R\|_2+(B+U)\|D\|_2).
  $$
  Indeed multiply $(F-U)(F+L)$ by $F^2$, split the signs and use Cauchy. The two errors can be computed purely from spectral mass if the envelopes are built as convolutions with the sites. For example $f\le0$ past one and $f\le u$ inside gives $U=u/\rho-\hat f(0)$. A nonnegative $g$ gives $L=\hat g(0)$. Preliminary numerical filters give room for this approach. The error terms still require a useful global supremum bound (or a better treatment of the residual), especially if the spectral band does not have a gap on each side.

For the radial correction, expand $P(1-|k-l|^2/(2q))$ on pairs of exact spheres. The Gegenbauer coefficient matrices have a positive term of rank one plus a remainder of order the square of the width, controlled by the Bessel estimate on the actual sites. A degree with zero coefficient may need a small positive coefficient to absorb derivatives. Check the effect before investing in other details.

The purpose of this calculation is to get an unconditional inequality using information beyond linear bounds, and to test whether it does anything on the family near our numerical ceiling. A rejection of one formal fit by itself would not improve the density theorem.
