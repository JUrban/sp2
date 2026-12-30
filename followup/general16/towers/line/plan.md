# Can we remove the condition on checkerboard heights?

December 30. The results in [sprint/a17](../../../../sprint/a17/README.md) leave a line of free heights open for single checkerboard layers in dimensions fifteen and sixteen. These cases are natural tests for an inequality at occupied sites. A direct approach emerged while considering the geometry of the smoothed field at the layers of Barnes–Wall.

At separation $\sqrt2$, use $d=14,15$ horizontal coordinates. Write $c_i=\cos(2\pi x_i)$ and $z=\sum c_i$. With $t$ twice the height difference, take
$$
 L(t)=\frac{\mathrm{sinc}^2(t)}{(1-t^2)^2},\qquad A=(1-t^2)L,\qquad J=(7-t^2)L=A+6L.
$$
Here sinc uses $\pi t$. The height functions $A,L$ should both be positive definite. The candidate for $d=14$ is $A+Jz/14$. For $d=15$ try
$$
 A+\left(\frac A{15}+\frac J{15}\right)z+\frac{2J}{210}\sum_{i<j}c_i c_j.
$$
Both have horizontal constant term $A$ of integral $1/2$ in height. Frequencies of norm squared one or two exhaust their corresponding dual shells of $D_d$, which should allow different orientations by averaging and then matching all frequencies common to two layers.

Set $y_i=(1+c_i)/2$, and write $R=\sum y_i$ in the first case, $R=\sum y_i-\sum y_i^2/\sum y_i$ in the second. Both signs amount to $(7-t^2)R\le42$. Bound $y_i\le(1-u_i)^2$ with $u_i=4\,\operatorname{dist}(x_i,\mathbb Z)^2$. The separation gives $7-t^2\le\sum u_i+3-4\max\sqrt{u_i}$. Push the $u_i$ apart at fixed sum and maximum. It should suffice to certify a short list of bivariate polynomial inequalities.

The desired conclusions are rates at most 16 and 32 layers per unit height respectively, with equality forcing the half-unit grid in periodic examples. More generally, study how the same kernels could free a second coordinate or restrict vacancies and horizontal perturbations.
