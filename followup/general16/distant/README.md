# Distant pairs in arbitrarily chosen directions

**[Thin annuli with sparse direction samples](spheres/README.md)** · [Eight-page proof](spheres/spheres.pdf). Any positive relative excess $h$ forces displacements with squared length separated from the even integers on all but $O(1/h)$ dyadic intervals of radii, even in a small set of testing balls on each sphere. Their centers may be rotated together arbitrarily.

**[Constant-size tests at arbitrary distances](steps/README.md)** allow a finite arithmetic progression of window centers with any step. The radius and number of windows are independent of the step. The new theorem tests closeness to even integers within these windows.

[Eleven-page proof](distant.pdf) · [LaTeX source](distant.tex) · [First plan](plan.md) · [Directional extension](regions.md) · [Research notebook](../NOTEBOOK.md)

For a packing of unit balls in dimension sixteen, choose an open set $U$ of displacements containing arbitrarily large balls. The set need have no symmetry. There are a finite cutoff $D$ and a small tolerance $\epsilon>0$ such that the following implication proves the sharp upper density $\pi^8/(16\cdot8!)$.

If the vector $y-x$ between centers lies in $U$ and has length below $D$, its squared length must avoid all the intervals
\[
  (4m+2+\epsilon,\ 4m+4-\epsilon),\qquad m=1,2,\ldots .
\]
This is an extra hypothesis. Separation of the packing still applies everywhere. The conclusion includes a quantitative local stability estimate and the classification of periodic equality cases, including nonlattice ones.

## What one may discard

* Every pair through any prescribed distance can be left untested. For example one can begin beyond the first million intervals.
* One may use displacements only in a prescribed cone of arbitrarily small positive opening angle.
* One can choose any sequence of open balls of radii tending to infinity. They may go off to infinity on one ray extremely rapidly. Testing pairs with displacement in some finite initial segment suffices.

The same $\epsilon$ works for all choices. The cutoff and the length of the initial segment are existential and depend on the choice. This does **not** solve unrestricted optimality. A denser packing would have to exhibit a positive proportion of disjoint violating pairs in every such test, as quantified at the end of the paper. In particular its set of violating displacements would have to be relatively dense, meaning it would meet every sufficiently large ball.

## How to read the proof

* Sections 2–3 work in every dimension. An omitted open arc of limiting squared distances modulo a period gives total boundedness of the rows of that matrix, assuming positive upper density in large balls well inside the test region. Passing to translated configurations requires keeping the original quadratic phases. Applying the same Fourier observation a second time to the marked limit avoids an error that could otherwise grow with the translation. A set of positive upper density has relatively dense differences. This turns the uniform row bound into recurrence of short distances for the directional version.
* Sections 4–5 treat invariant measures away from the reference family. Finite invariant measures are handled by averaging over the prescribed balls. Infinite measures with integrable fitting error can see isolated defects. The projection of the error onto invariant functions separates the finite restrictions from the part with reference patches deep inside the test region. Each extra point there has an orthogonal frame of 32 nearest receivers, each assigned mass $1/32$. If all receivers get one unit, alternating reflections give periods, then the original tests give a reference. Rotation of the reference rotates the test region too.
* Section 6 proves the bounded cutoff. Normalize by mean fitting error. A local volume identity and a cutoff depending logarithmically on a smoothed error preserve the required sign in a limit of periodic packings. A buffer argument gives the estimate on arbitrary balls.

The inputs are the [modular pair, equality list, local estimates and stability theorem](../../solo16/modular.pdf), the [smoothed balance of Section 2](../aperture/aperture.pdf), and the elementary [finite counting argument in Section 3](../gap/gap.pdf). No numerical solver is used. This is a research draft for independent mathematical review.
