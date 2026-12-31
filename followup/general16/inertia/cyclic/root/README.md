# Can a single pair statistic recognize a lattice?

**[Eight-page proof](pattern.pdf) · [LaTeX](pattern.tex) · [Cyclic kernel](../cyclic.pdf) · [Independent sums](example.py)**

Yes, on autocorrelations of actual packings in dimension sixteen. Keep the **vectors** in the displacement distribution $\Gamma$ and normalize per site, including zero. With the polynomial Gaussian $K$ from Theorem 1 of the first paper at $\alpha=\pi$, compute
$$
 D=-\iint K(x,y)\,d\Gamma(x)\,d\Gamma(y).
$$

* $D$ is nonnegative without separation, even for combinations of weighted autocorrelations. It is unchanged on passing to diffraction.
* Among limits of finite unit ball packing autocorrelations, zero holds exactly for the counting measures of discrete subgroups, including lower ranks. At a positive limiting number per unit volume in growing balls, zero forces a full-rank lattice as the limiting displacement measure.
* For every finite unit ball packing with at least two sites in a ball of radius at least one, containing at least a fixed positive number per unit volume, $D$ is comparable to the mean squared error in fitting **one common packing lattice** to all the stars of neighbours. The distances in the error are smoothly weighted through infinity. Theorem 1 gives the comparison in both directions. The geometric comparison also has a simpler formula (1.4) using the variance of superposed bumps. The analytic statistic has the additional Fourier symmetry.
* In particular $16\rho\le 1+C D$ for limiting autocorrelations in growing balls with number density $\rho$, by the [varying-lattice theorem](../../../forces/heat/README.md). The constant is existential. The first three results are independent of the earlier lattice optimality proof. The density consequence uses it. No result here forces small $D$ in an arbitrary dense packing. Even some optimal examples have positive $D$.

The proof varies site weights twice. First a cubic expression proves copositivity by minimizing a quadratic expression on the probability simplex. Second, perturbing weights on sparse sites and then in proportion to deviations of a Gaussian sum controls the mean squared discrepancy linearly. One may infer a common lattice by comparing the reference pattern to itself shifted by nearby basis representatives. The shifted comparison always uses errors **closer** to zero to extend the conclusion all the way to infinity.

## Checks

The analytic proof uses the [two exact checks](../README.md) for the kernel. Section 8 tests its evaluation on two translates, moving alternate layers. The physical and spectral sums factor into products of one-coordinate Gaussian moments. They include explicit bounds on the omitted infinite tails. The enclosures overlap for all seven tests through a displacement of $2^{-20}$, where $D$ is about $1.361\cdot10^{-17}$. For a replay from this directory run

```sh
python -B ../verify.py
python -B ../direct.py
python -B example.py | diff -u example.log -
```

Use Python with assertions enabled, SymPy and python-flint. The numerical example has no role in the proof. The analytic steps still need outside review, especially the perturbation leading to (4.5) and the all-distance estimate in Section 6.
A [local limit of this approach](shells/README.md) is relevant when using weighted cyclic inequalities to bound counts. Allowing an arbitrary multiplier depending on a short displacement cannot exclude the earlier seven-shell pair below distance 3.2, even with zero radial variance and all angular orders. The obstruction uses a separate exact table and also works for 25 percent larger masses on those spheres.
