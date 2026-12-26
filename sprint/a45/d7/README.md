# A local volume improvement in dimension seven

The [localized certificate](LOCALIZED.md) lowers the unrestricted endpoint to **0.316145255100659**. Run `venv/bin/python sprint/a45/d7/localized_verify.py` from the repository root for the combined checks. It builds on the [nested estimate](NESTED.md), [first-shell pair correction](PAIRS.md) and [signed angular estimate](SIGNED.md). The simpler argument below develops the shared setup.

[Discovery notes](DISCOVERY.md) explain the obstruction at Li’s crop radius and how the signed corrections and radial tangents were found.

## Initial uniform three-neighbor estimate

For any packing of congruent balls in $\mathbb R^7$, the density is strictly below **0.316164467986471** using the [915 millionths exterior estimate](../../a39/README.md). The improvement comes from a new local bound on the cropped volume, retaining the positive matrices as well as a uniform three-neighbor margin. The check is [verify.py](verify.py). From the repository root run

~~~sh
venv/bin/python sprint/a45/d7/verify.py
~~~

Use python-flint and NumPy with assertions on. The [log](replay.log) shows the calculation. This is a mathematical proof with computer-assisted inequalities. It uses the pinned [Hesse package][hesse] as an external input. The project's [earlier replay](../../../flags/external/7/replay.log) checked its two Python paths. The verifier here checks the additional inequalities.

## 1. Keeping the signs

Use Hesse's [assembly](https://github.com/janahesse580-star/sphere-packing-7d/blob/cdcbd96729f96af0f2a95ff294624ad380a4825d/paper/assembly.tex), [local sums](https://github.com/janahesse580-star/sphere-packing-7d/blob/cdcbd96729f96af0f2a95ff294624ad380a4825d/paper/energies.tex) and [caps](https://github.com/janahesse580-star/sphere-packing-7d/blob/cdcbd96729f96af0f2a95ff294624ad380a4825d/paper/caps.tex), retaining the package notation. The minimum center distance is two. Here $Q=R^2=1.62$ and the half-open distance shells start at $2,2.005,2.14,2.355$ and end at $2.546$. For $l=0,1,2$ let $n_l$ count neighbors in the first $l+1$ shells. Then $n_l\le N_l$ for $N=(144,220,414)$. Work in millionths of volume, denoting $10^6$ by $M$.

The Bonferroni upper bound on the union of caps has a negative double-overlap term and a **positive** triple-overlap term. The retained saving in Hesse's local bound on the union plus the neighbor sum of $g$ is at least
$$
 M\left(Q_2+Q_3-\sum_i D_{s_i}(d_i)\right)+
 \sum_{\{i,j,k\}\subset I_2}\tau_s(a,b,c),
$$
where $Q_2$ is the radial positive sum, $Q_3$ includes all nested and localized positive sums, and
$$
 \tau_s=M\left(\sum_{l=s}^2\big(p_l(a)+p_l(b)+p_l(c)\big)
                   -T_s(a,b,c)-\Pi_{ijk}\right).
$$
Here $s$ is the largest shell index among the three neighbors and $a,b,c$ are their angular cosines at the central site. Indeed, the pair sign test pays $(N_l-2)p_l$ per pair, enough for all $n_l-2$ triples containing that pair. The pair redistribution, omitted outer triples and Fourier tail are unchanged. This inequality follows by retaining these terms in the expansion preceding Hesse's cell bound. In particular no reversal of the triple sign or extra use of a pair payment is involved.

## 2. A radial tangent and the angular constants

Write $\Phi=\sum_i\phi(d_i)$ in Hesse's 14-coordinate basis. Let $c$ be the rational column in [radial.py](radial.py). The positive-degree parts of $Q_2$ are nonnegative. Minimizing the degree-zero part less $c^\top\Phi$ gives
$$
 M Q_2\ge C+ M c^\top\Phi,\qquad
 C=M\left(\theta-\tfrac12(z-c)^\top A_0^{-1}(z-c)\right).
$$
For each nested angular sum at one anchor, its augmented degree-zero term is at least $(r_l-v_l^\top B_{l0}^{-1}v_l)/6$ by completing the square. For the localized sum use the identical formula with the leading seven coordinates in its first matrix. All remaining degrees contribute nonnegatively. The [matrix checks](common.py) and [radial checks](radial.py) give
$$
 M Q_3\ge\sum_l w_l n_l,\qquad (w_0,w_1,w_2)=(0.116,0.118,0.014)
$$
including the localized constant in $w_0$. They also verify for $d$ throughout shell $s$
$$
 M(c^\top\phi(d)-D_s(d))+\sum_{l=s}^2 w_l+9.1[s\le2]\ge0 .
$$
Thus the terms before the triple sum contribute at least $C-9.1n_2$.

For this last check, write $t=7d^2/4$ and $g(d)=e^{-t}p(t)$ with the normalized Laguerre coefficients of Hesse. On the shell affinely rescaled to $[0,1]$ let $b$ be the polynomial in the last inequality after division by $M$, omitting $-g$ and replacing $\pi$ and $R$ in the single cap by rational upper bounds. The single cap's extended integral is nonnegative even beyond $2R$ so these substitutions lower the test expression. The verifier proves
$$
 b\sum_{k=0}^{70} t^k/k!-p(t)-
 \|b\|_1\frac{t_1^{71}}{71!(1-t_1/72)}\ge0
$$
by rational Bernstein subdivision. Here $t_1$ is the right endpoint value and $\|b\|_1$ sums absolute power coefficients. The last term bounds the omitted exponential tail in the product. Division by $e^t$ proves the check. The tangent was found by a concave quadratic optimization of its intercept under sampled linear restrictions. Only the exact checks matter.

## 3. Triple bound

The new check is $\tau_s\ge0.001$ uniformly in all three shells. [triples.py](triples.py) calculates the polynomial
$$
 U=M\left(T_s-\sum_{l=s}^2\big(p_l(a)+p_l(b)+p_l(c)\big)\right).
$$
Sort $a\le b\le c$ by symmetry. The domain for each is $[-1,1-2/E_{s+1}^2]$, split at $1/2$ and for the innermost shell also at the six localized breakpoints. The transverse Gegenbauer kernel of degree $l$ is expanded by replacing each term $u^{l-2j}$ of the normalized polynomial in dimension six by
$$
 (c-ab)^{l-2j}(1-a^2)^j(1-b^2)^j .
$$
Multiply by the corresponding two feature polynomials and the entries of the matrix. The localized features depend on the respective intervals. The cyclic average implements the symmetrization because the blocks are symmetric. For the prices the cyclic sum already has the desired normalization. The maximum degrees on each axis are $10,10,6$ for $s=0,1,2$ respectively.

For an interval $[x,y]$, the coefficient of $t^k$ at Bernstein index $i$ and degree $n$ is
$$
 \sum_r \binom{i}r\binom{n-i}{k-r}y^r x^{k-r}/\binom nk .
$$
Expand $(x(1-z)+yz)^k(1-z+z)^{n-k}$ to see this formula. Transform each axis of $U$ and of the Gram determinant $G=1+2abc-a^2-b^2-c^2$ to the Bernstein basis. The basis functions are nonnegative and sum to one. Round coefficients upward to integers at scale $10^7$. Bisecting the longest side uses midpoint subdivision on its axis. In each coefficient line $v_i$ the left child has coefficients
$\lceil2^{-i}\sum_{j=0}^i\binom ij v_j\rceil$ by Bernstein expansion at $z/2$. Reversing the input and output gives the right child. Upper bounds are preserved. Skip impossible order or a strictly negative determinant upper bound.

Write $m=0.12-\tfrac12\sum\operatorname{dist}(1/2,[x,y])$ with the sum over axes. If $m\le0$, the overlap vanishes by Hesse's completed-square inequality. To check $U\le-0.001$, compare the largest coefficient or use a nonnegative multiplier of $G$. On the integer nets write $V=U+10^4$, meaning a shift of every scaled coefficient. The verifier chooses an integer $t\ge0$ and checks every coefficient of $10^4V+tG$ is nonpositive. This suffices since the true determinant is nonnegative. Signed 64-bit arithmetic is safe. The checked initial magnitudes are below $2^{48}$ for $U$ and at most $10^8$ for $G$. Subdivision uses nonnegative matrix rows summing to at most $2^{10}$ before the shift and cannot increase the unshifted input bound after upward rounding. The multiplier is at most $10^9$ and is computed only on positive $V$ and negative $G$ by integer division.

If $m>0$ the determinant is bounded below by the least corner value $D$ by separate concavity. We require $D>0$ for an overlap test. Use first the coarse upper bound $M\pi^2m^5/(120\sqrt D)$, then if needed the transverse-centering bound of Hesse's cap section. [volume.py](volume.py) implements the latter box formulas with rational arithmetic. In its notation the upper bound is
$$
 \frac{M\pi^2 A^5}{120\sqrt D\,\beta^3}
 \mathbb E\sum_{n=0}^6
 \frac{60(2n+2)!}{n!(n+5)!}
 \left(-\frac{A}{\beta^2}
  \left(\frac1{q_+}+\frac{\sum h_i^2-1/3}{L_+}\right)\right)^n .
$$
Use zero when $M$ in Hesse's box formula (the parameter before subtracting $Y_-^2/q_+$) or $A$ is nonpositive. The expectation uses uniform two-simplex moments $\mathbb E h_1^i h_2^j h_3^k=2i!j!k!/(i+j+k+2)!$. The verifier bounds $\pi^2$ above by $9.87$ in the coarse test and $9.8696045$ in the finer one, and compares squares only after checking the available margin is nonnegative. A box passes if this overlap fits under $-0.001$ less the upper bound on $U$. Every undecided box must be subdivided or the run fails.

## 4. Assembly and density

As $0\le n_2\le414$, the improvement exceeds 440 millionths by the exact minimum of
$$
 C-9.1 n_2+0.001\binom{n_2}3 .
$$
Add $0.000440$ to the linear coefficient in Hesse's assembly quadratic. For number density $\rho$, the [exterior estimate](../../a39/README.md) and the original periodic cancellation and Fourier argument give
$$
 \rho(VR^7-\theta-L_{\rm tail}-g(0)+0.000440)
   +\rho^2\widehat g(0)\le 1-0.000915,\qquad V=16\pi^3/105 .
$$
All packings reduce to this bound by Hesse's periodization and saturation argument. Both coefficients are positive. [verify.py](verify.py) uses Arb intervals to evaluate the positive root times $V$, strictly below the stated upper endpoint.

## Certificate attribution

The file [coeff.json](coeff.json) is unchanged from [janahesse580, *A computer-assisted upper bound for sphere packing in seven dimensions*, version 2.0.0][hesse]. The certificate data are used under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The verifier authenticates their SHA-256 digest. The Hesse local sums, geometry and Fourier result are external inputs. The supplementary scripts implement the new tests independently.

[hesse]: https://github.com/janahesse580-star/sphere-packing-7d/tree/cdcbd96729f96af0f2a95ff294624ad380a4825d
