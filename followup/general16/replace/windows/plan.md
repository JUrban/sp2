# Can a sharp estimate survive changing the model on each window?

29 December, 15:19 UTC. [The hole theorem](../backbone/README.md) starts from one fixed sublattice and very small movements. Try to take away that global choice and allow arbitrary vacancies. The key issue is counting through overlap regions. A separate density proof on each ball gives a surface term on each, which need not disappear as the observation region grows.

## A transfer rule

Take a closed, translation-invariant family of model configurations. Suppose each admits a decomposition into at most a fixed number of classes. For each class there is a bounded signed convolution measure of mass one, supported on a fixed ball, taking the counting measure of that class to at most $\rho_i$ times Lebesgue measure. Let $\sum\rho_i\le1/16$, and require that simultaneous saturation in the entire space forces a periodic even reference.

There should then be a **single** nonnegative radial function of mass sixteen giving a pointwise upper bound of one on all the configurations. Start with a positive function of polynomial decay, smooth it to small frequency support and then invert the initial convolution separately for each class. If the frequency support is small enough the quotient corrects the kernel by a uniformly small relative error at every point. Thus equality at one point already forces a reference. Use the universal estimates before the sign test of [the modular stability proof](../../../solo16/modular.pdf) to join regions close to full references to those with a fixed deficit. I expect a sharp localized result with an allowance for arbitrary other windows.

## Two line grids

Try to cover a window by subsets of two independently chosen isometric copies of $\mathbb Z^{15}\times\mathbb R$. In each grid a box of sides $2,\ldots,2,1$ has at most 1024 sites away from boundaries. The code used here has length 15 and distance four. A 16-entry linear inequality should force common parity at saturation. Slide the height-one strip. At a change of code all points have to change at once because a newcomer is at horizontal distance at least three in Hamming distance from the departing points. Neighboring cubes share points and synchronize the phases. At full saturation this should force a translate of the integer lift of an extended perfect code. The other grid must then use only the half-integer holes of that first grid. Check in both directions.

The same convolution method should include subsets of the grids from the hole theorem and allow both types of test in different balls. The main open problem is finding sufficiently general configurations for which the convolution inequality and equality recognition hold.
