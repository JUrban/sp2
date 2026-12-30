# Switching the allowed distance bands

[Six-page proof](reverse.pdf) · [LaTeX](reverse.tex) · [Exact check](exact.py) · [Log](exact.log) · [First plan](plan.md) · [Spherical experiments](caps.md)

For unit balls choose a squared radius $16\le S\le\infty$. Below it allow contacts and noncontacts in the **complementary** bands $[6,8],[10,12],[14,16],\ldots$. Above it use the original bands $[4,6],[8,10],[12,14],\ldots$. The switching value itself is allowed. At $S=16$ the first three noncontact intervals become $[6,8],[10,12],[14,18]$.

* The sharp number density bound $1/16$ holds with the following additional test. At a center $p$ and each contact $q$ form a cap of neighbors of $p$ touching it and at squared separation at least 14 from $q$. Require that no cap contain five mutually touching points. It suffices to exclude squared distances in $[14,8+2\sqrt{48/5}]$ **within a contact sphere**. The restriction need not hold elsewhere. Alternatively, allow one exceptional cap per nineteen ordinary ones with at least two members, counting across centers. The theorem includes periodic equality and a quantitative form.
* The new kernel $G=(24576/5)f-A$ is positive definite with exactly opposite signs to the [modular kernel](../../../../../../../solo16/modular.pdf) $f$ for distances above two. Here $A$ is the scalar contact function of the [Gaussian interpolation paper](../../../../pole.pdf) and the [matrix paper](../quad.pdf). The coefficient is the smallest possible and raising it gives a unique change of sign rule at any desired radius. For arbitrary packings (6.1) gives a signed pair estimate. Even on a finite set with even squared separations the comparison bounds the contact spectrum on both sides.
* The unresolved case includes high multiplicity of the exceptional configuration. The [small SDP](experiments/star.py) is exploratory. Its sampled relaxations gave inaccurate solves consistent with large caps. Their output is not used as a proof. No conclusions about unrestricted density follow without a separate bound on the signed sum.

Run from here with Python 3.10 or later and the standard library.

~~~sh
python -ISB exact.py | diff -u exact.log -
~~~

This checks the zonal and cap polynomials, switches in the two variance bounds, and the constants in the proof. In the log the strict integer upper bounds 18433 at multiplicity eight mean exact values 18432. The comparison of Laplace integrals and the passage to the density inequality are analytic. The periodic equality argument uses [the visible-frequency paper](../../../../../../visible/visible.pdf).
