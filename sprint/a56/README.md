# Radial Cohn–Elkies certificates above dimension 279

The new certificates bound the fraction of Euclidean space covered by equal balls in a packing. Comparisons use the strict decimal upper bounds in [a06](../a06/certificates.csv). The verifier only needs the certificates, the results table, that file and python-flint. It does not import the numerical optimizer or rely on its precision.

## Proof

Use Fourier phase $-2\pi i x\cdot y$. Put $a=n/2$, $s=2\pi|x|^2$ and let $L_j$ denote the Laguerre polynomial of parameter $a-1$ normalized to take value 1 at zero. A certificate gives integer coefficients $z_j$ and a positive rational threshold $s_0$. Write

$$P(s)=\sum_j z_j L_j(s),\qquad H(s)=\sum_j(-1)^j z_j L_j(s).$$

The Fourier transform of $e^{-s/2}P(s)$ is $e^{-s/2}H(s)$ in the frequency variable. Indeed the generating function for $(a)_jL_j(s)/j!$ multiplied by the Gaussian is
$(1-t)^{-a}\exp[-\pi |x|^2(1+t)/(1-t)]$. Fourier transformation near $t=0$ replaces $t$ by $-t$. Here $(a)_j$ is the rising factorial.

The checker proves $P(0)>0$, $H>0$ on $[0,\infty)$ and $-P>0$ on $[s_0,\infty)$. Scale the minimum separation to $r=\sqrt{s_0/(2\pi)}$. For a periodic packing of number density $\rho$, Poisson summation of the Gaussian times $P$ over all ordered differences, averaged per center, gives at least $\rho H(0)$. Each frequency contributes the nonnegative Fourier transform times a nonnegative squared modulus, and the zero frequency gives the displayed lower bound. On the physical side only the diagonal terms can be positive, so this sum is at most $P(0)$. Passing from periodic packings to general packings costs a vanishing boundary fraction. In each cube of side $L$ remove centers within $r/2$ of its boundary, then repeat periodically. The affected volume of the original packing in the cube is $O(L^{n-1})$. For spherical averaging windows first tile their interiors by cubes, take the radius to infinity and then let $L$ grow. Multiplying the number density by the volume of a ball of radius $r/2$ yields

$$\Delta_n\le\frac{(s_0/8)^a}{\Gamma(a+1)}\frac{P(0)}{H(0)}.$$

The verifier encloses this expression in Arb and proves it strictly below the printed decimal. It checks the comparison of decimal upper bounds using exact rationals.

## Checking the polynomials

For $Z(t)=\sum_j z_j t^j$, construct $Z(1-t)$ and $Z(t-1)$ over the integers. Divide their coefficients at degree $k$ by $(a)_k$ with Arb enclosures. This gives $P$ and $H$ by the explicit expansion
$L_j(s)=\sum_{k=0}^j \binom{j}{k}(-s)^k/(a)_k$.

The interval positivity proof uses the [a18 ray test](../a18/README.md). Cuts are arbitrary rational hints. Given consecutive endpoints $u<v$ and polynomial $p$, set $q(t)=p(u+(v-u)t)$. If $q^*(1+x)$ is positive for all $x\ge0$, with $q^*(x)=x^d q(1/x)$, then $p$ is positive on $(u,v]$. The start point is checked separately. For the final ray we test $p(u+x)$. Each auxiliary ray polynomial $h$ with strictly positive coefficients passes. Otherwise the checker requires positive constant and leading coefficients, then recurses on $h(1+2x)$ and $h^*(1+2x)$. These cover $[1,\infty)$ and $(0,1]$. A failed coefficient test or excessive recursion depth rejects the certificate. For speed we first translate $p$ to the start of a batch of intervals at high precision, and translate within the batch at reduced precision. Both stages preserve Arb enclosures.

For each batch of intervals with endpoints $b<c$, write $p(b+(c-b)t)=\sum_j c_j t^j$. On $0\le t\le1$ it suffices to check a lower polynomial of much smaller degree. Indeed
$$\sum_{j\ge k} c_j t^j\ge -t^k\sum_{j\ge k}|c_j|.$$
The checker may replace the whole tail with this single lower term. The replacement is only used within the batch. The unbounded final ray always uses the original polynomial.

## Finding candidate witnesses

The pilot LP in [pilot.py](pilot.py) adapts [a18's fit routine](../a18/fit.py) to the new reference densities and degrees. The contact threshold and the nearly active constraints supply proposed positions. Points of positive sign refer to the physical polynomial and those of negative sign to its Fourier partner, evaluated at the absolute value. [search.py](search.py) interpolates the positions between pilots using [a18's matching](../a18/hermite.py). [nodes.py](nodes.py) then solves the Hermite system with one Fourier normalization, one physical contact value and a value and derivative at each proposed double root. The imposed values are displaced slightly into the required sign. Dyadic rounding and clearing the common denominator give integer coefficients.

An optional refinement needs no new linear program. Write $M$ for the square Hermite matrix with rows for $H(0)$, contact, and then pairs of rows $g(u)B(u),g(u)B'(u)$ where $B$ is a row of normalized Laguerre evaluations including the appropriate signs. The weight $g(u)$ is proportional to $u^{n/2-1}e^{-u/2}$. Solve $M^T y=\mathbf 1$ to express $P(0)$ in this basis. Ideally the derivative multipliers vanish. If the two multipliers for a node are $v,w$, put $\lambda=v-wg'/g$. Its contribution is
$$
v g B + w g B' = \lambda g B + w(g B)'.
$$
This is the linearization of a single weighted evaluation with multiplier $\lambda$ at $u+w/\lambda$. [refine.py](refine.py) shifts each node by this amount with a cap, recomputes the multipliers and repeats. The trial positions have no role in the proof beyond providing cuts. No claim of numerical convergence or optimality is needed.
