# Can the two tests certify the target when the known obstruction is allowed too?

[Eight-page final step](sharp.pdf) · [LaTeX](sharp.tex) · [Review route](../../../../README.md) · [Arithmetic checks](audit.py) · [Output](audit.log)

**Yes, under both shell restrictions below.** Take stationary four-point packing data with nonnegative factorial moments. Require positive squares of counts of degree up to two, plus positive squares of affine counts with two sites marked. In the usual minimum-distance-two scale, assume
$$
 |x-y|^2\in 2\mathbb Z\cup (4/3)\mathbb Z,\qquad
 |h|^2\in\mathbb Z\cup (3/4)\mathbb Z
$$
for the pair measure and its Fourier transform respectively. Then the center density is at most $1/16$, sharp. At equality the two supports reduce to the first sets in each union. No prescribed grid, label system, angular data or realization by actual configurations is required. The unrestricted problem is open.

The [weaker hierarchy](../../../../../../README.md) admits a value 1.001129 times the target on this same class even using six points. The difference is the ability to square an arbitrary count of pairs. These examples therefore distinguish the tests on an optimization problem whose true value is the 16-dimensional target.

### Quantitative statement

The paper uses minimum separation $\sqrt3$. Denote the intensity by $\rho$ and masses of the pair measure and its Fourier transform at **squared** lengths by $\gamma[s],\widehat\gamma[s]$. Set
$$
 c_B=4096/6561,\qquad c_A=(7+\sqrt{145})/32,\qquad
 \rho_A=\gamma[4]/480-\gamma[10]/276480.
$$
Then $0\le \rho_A\le\rho$ and
$$
 \rho^2\le\widehat\gamma[0]\le c_B\rho-(c_B-c_A)\rho_A-\widehat\gamma[4/3]/32.
$$

### Review priorities

1. **Pages 2–4.** The first component of the split data has a parity frequency gap. Adding a distance phase modulo three multiplies each broad parity average by $3^{-8}$. Check the two matrices mapping the cusps, including the sign of the lower row. The filter contains a cosine squared to kill the entire second family, including the noninteger squared distances.
2. **Pages 4–6.** The calculation uses the [two Euclidean squares](../../../../../../product/wave/README.md). Deleting the fourth site by monotonicity would be unjustified for a signed distribution. Instead a Gaussian in the parallelogram defect is an average of modulations. Apply the marked square before taking the limit. The resulting two norms have only coincident sites in the limit. A uniform estimate under linear modulations rules out derivatives on the exact parallelogram.
3. **Pages 6–7.** The two scalar inequalities need only positivity of parity patterns after averaging. The final variance is taken on the whole law. No probability weight or fixed total is assigned to either component.

Run `python3 -ISB audit.py` with assertions enabled. The check derives the theta coefficients, tests the congruence calculations and evaluates the new phase identity on $D_{16}^+/\sqrt2$ by integer arithmetic in the 48th cyclotomic ring. It sums over all coordinates by convolution without listing lattice tuples. For the other two squares also run the [previous audit](../../../../../../product/wave/audit.py) with SymPy. Neither program checks the functional analysis. These are research drafts requiring independent review.
