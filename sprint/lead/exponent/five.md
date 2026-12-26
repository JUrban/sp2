# Finite application of the five-point inequality

The [five-point proof](../../a14/duplicate.md) is effective through the [finite spherical estimate](../../a15/radial.md). Combining it with the [localized contour theorem](finite.md#variable-slit-and-alternative-envelope) yields, for every integer $n=2m\ge 2\cdot10^{24}$,
$$
 -\frac{\log_2\Delta_n}{n}\ge\frac12\log_2(2\pi/e)+2.29\cdot 10^{-11}.
$$
For $n\ge10^{27}$ replace the last term by $2.3377\cdot10^{-11}$. The finite weighted Gaussian operator conclusion of the localized theorem holds with the same parameters evaluated at $Y_0=3.9541$. The density is the occupied fraction in unrestricted packings.

## Finite margins

Suppose, after joint normalization, the gap is at least $q_0$ as defined in the localized theorem. In particular $q>.6366$. We check that the packet estimate on this slit holds in the entire claimed dimension range. As in the five-point proof use the directed checks in [duplicate.py](../../a14/duplicate.py).

For $m\ge10^{24}$ the $o(1)$ in the hemisphere-lift bound on each shell with upper endpoint $L\le4$ can be replaced by $10^{-7}$, by the finite spherical estimate. In particular
$$
 1+22e^{-m(.00005-10^{-7})}<2,\qquad
 (590+2)e^{-m(.00022-10^{-7})}<e^{-.0001m}.
$$
This gives both bounds (2) there. In the easy regions, the tail $|G|^2\ge10$ costs at most $8e^{-m(2+\log(.7))}$ in units of $N(t\ell)^{-m}$, and the tail $J\ge.51$ costs at most $8e^{-.001m}$ by the strict margin checked in the script. The sum of both costs and $4\cdot10^3\sqrt{32}e^{-.00005 m}$ is less than 1. Thus (1) there holds, including the factor four for the corner choice.

The dyadic weighted proof uses the bound $160\ell^{-m}\|u_I\|_4^4$ on the squared packet norm and the same bound on the other packet as before. Thus $7$ is a valid two-class constant as in the [finite slit proof](../../a15/slit.md#normalization-and-packets), and the combined constant including diagonal removal is at most $m^2$. The ratio $\Im z/\Re z$ at $z=Z(1/2+iY)$ exceeds $3.891$ for $Y\ge3.9541$ by the increasing expression in the five-point proof. This verifies the localized theorem's required input.

Finally $b=.318\pi/(2\cosh^2(\pi Y_0))$ lies between $3.24224\cdot10^{-11}$ and $3.24225\cdot10^{-11}$. Evaluating $(1-\eta)b/(2\log 2)$ at $m=10^{24}$ and $m=5\cdot10^{26}$ gives the stated gains by monotonicity. The [margin script](check.py) also checks the alternative gamma proof at $m=2\cdot10^{27}$.
