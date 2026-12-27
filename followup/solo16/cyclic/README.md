# An unrestricted upper bound for lattices in dimension 16

**Theorem under review.** For any lattice packing of equal balls in $\mathbb R^{16}$,
\[
 \Delta\le\frac{483120840832247996}{32767500000000327675}<0.014743902978020 .
\]
This is within 0.244% of the density of Barnes–Wall. Optimality is open. The proof uses no restriction on the lengths beyond the packing condition. The lattice hypothesis matters throughout.

Use the [triangle inequality on parity classes](argument.md) with the [integer certificate](witness.json). Divide every entry of z, b and G by the common scale. The entries of b give $B,w_0,h$ followed by the Bernstein coefficients of $w$ in the variable $1+(a-2)/\tau$. Here $\tau=29/100$ and $\rho(b)=\max(0,1-(b-2)/\tau)^2$. Take $V(r)$ to have entries $(2-r) T_j(2r-3)$ for $0\le j<6$, with the Chebyshev polynomials of the first kind. The normalized angular degrees are $0,2,\ldots,12$ and the Laguerre indices are $0,\ldots,59$.

## Exact verification

Run in this directory with NumPy and python-flint. Keep the parent directory and its files in place.

~~~sh
python -B verify.py
~~~

See [the verification output](verify.log). The programs test strict positivity where possible and terminate with an error on an undecided test. No numerical optimization is needed for the proof.

1. [Scalar and matrix checks](tests16.py) use Sylvester's criterion, rational univariate subdivisions on rays and intervals, and the degree 152 and 153 Taylor polynomials of the negative exponential. The latter enclose $e^{-t}$ for $t\ge0$ by the sign of the Taylor remainder. At most 21 long lines are needed by the trace bound in (2).
2. In (3), set $a=2+(r+s-2)v$ with $0\le v\le1$. First check $K\le0$ everywhere, even after removing the nonnegative taper $(2-r)(2-s)$. On the region $b\le2+\tau$ we have $r,s\le1+\tau$, and the charged polynomial is checked there as well. Clear $(rs)^6$. The programs use the Bernstein subdivision routines in [partner_check.py](../partner_check.py).
3. In (4) clear $S=(rsa)^6$. The [triangle check](verify.py) partitions each squared length coordinate into 16 equal intervals, leaving 816 boxes up to permutation. For a box with sorted zero-based labels $i,j,k$, the only possible charge is the one with last argument $a$ in interval $k$. Indeed the other two values of $b$ are at least $3-1/16$. The exact polynomial for the charge is used on its side of $b=2+\tau$. On a box meeting the threshold the proof can always omit the nonnegative allowance or subdivide.
4. For each of the three occurrences of $H(b)$, write locally $b=b_0+(2v_1+2v_2-v_3)/32$, with $v_j\in[-1,1]$ in the corresponding order, and $b_0$ the value at the center. For example $b_0=3+(4i+4j-2k+3)/32$ when the last label is $k$. Write $H^{(j)}(s)/j!=e^{-8s} f_j(s)$. Compute $f_{j+1}=(f_j'-8f_j)/(j+1)$. Through order 12 approximate each Taylor coefficient on this segment by a multiple of $2^{-96}$ and add an upper bound on the rounding error to the constant. With $d=5/32$, the absolute remainder is at most
\[
  d^{13} e^{-8(b_0-d)}\sum_\ell |[X^\ell]f_{13}(b_0+dX)|.
\]
   Bound the exponentials from both sides with Taylor polynomials through degrees 255 and 256. The result is a polynomial upper bound, applicable before multiplication by $S$.
5. The triangle check converts the polynomials to the tensor Bernstein basis, using integer matrix products for the local radial bounds. It rounds **down** on the lower bounds for the negative of the left side in (4), in units of $2^{-42}$, then rounds midpoint averages down. Each of the three rounded arrays has magnitude below $2^{60}$ before addition. Sums of up to three and their pairwise sums and differences fit signed 64-bit arithmetic. Thus a nonnegative test on a cell proves the required inequality everywhere on that cell.
## Independent arithmetic

Run a second check with the same dependencies.

~~~sh
python -B cross.py
~~~

This [implementation](cross.py) uses Schur complements for the matrices, the coefficient formula for Laguerre polynomials, a positive-exponential Taylor estimate in the single variable checks, and binomial expansions for the harmonic and Chebyshev polynomials. It works with unnormalized polynomial coefficients, clears exact denominators and maps intervals to rays. It certifies the triangle tests on a different partition with 12 intervals along each axis. The procedure in [partner_cross.py](../partner_cross.py) bounds each radial term on its interval by a polynomial using the reciprocal exponential at the center. All 364 initial boxes and 781 terminal cells pass. See [the record](cross.log). The two implementations share the mathematical argument. They can catch arithmetic or transcription errors, and leave the argument itself open for review.

The [optional numerical search](search/README.md) includes the grid and the optimizer output used to generate the certificate.
