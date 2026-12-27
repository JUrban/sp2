# Rigidity of E8 layers in dimension sixteen

[Read the ten-page research draft](layers.pdf) · [LaTeX source](layers.tex) · [Proof outline](plan.md)

The proof of the classification on a full $E_8$ base uses elementary geometry and linear algebra. The density corollary invokes [Viazovska's eight-dimensional theorem](https://arxiv.org/abs/1603.04246), including uniqueness among periodic packings. Compare [Conway and Sloane, Section 10](https://doi.org/10.1007/BF02574051) and [Salmon, Theorem 16](https://arxiv.org/abs/2607.25254).

In the unit-ball normalization, suppose the projected centers are precisely the covolume-one $E_8$, with an arbitrary translated and rotated copy of $\sqrt2 E_8$ over each projected point. The proof forces all layers into one finer $E_8$ and gives periods $2E_8$ in both factors. The exact data for such a packing are a binary array of size $256\times256$ whose rows and columns each occupy a translate of a maximal totally singular space. This finite description allows nonlinear arrays and changing orientations. It does not enumerate isometry classes.

The last section proves that both these arrays and the other family from the [modular argument](../modular.pdf) have identical shell counts at every center, with spherical 7-designs on all positive shells. Both families attain the Barnes–Wall density. Optimality for unrestricted packings remains open.

The optional script independently enumerates the 960 sets of nine incompatible labels, computes their incidence counts, checks the finite comparisons and constructs a nonlinear example using two layer orientations in each factor. Its [output](check.log) is included. The proof requires none of these computations. The mathematics awaits independent review.

~~~sh
python -B check.py
~~~

Use Python 3.10 or later. No external dependencies are required.
