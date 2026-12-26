# Discovery notes for the 7D certificate

These notes describe how to search for similar inequalities. The proof checks the rational data directly in [localized_verify.py](localized_verify.py). It does not depend on reproducing the optimization.

## Why the four-clique term disappears in the other 7D input

The pinned [Li package](../../../external/Felpix-Studios_sphere-packing/preprints/D5-D7/README.md) has squared crop radius $8/5$ in dimension seven. A point common to four caps lies within the crop radius of five sites, including the origin. Write $v_0,\ldots,v_4$ for the sites and $\bar v$ for their mean. Then
$$
 \frac15\sum_i\|y-v_i\|^2
 =\|y-\bar v\|^2+\frac1{25}\sum_{i<j}\|v_i-v_j\|^2
 \ge \|y-\bar v\|^2+\frac85.
$$
Only the centroid could be in the intersection. Thus every four-cap intersection has zero volume there. This rules out a positive four-cap correction by the [six-dimensional clique method](../CLIQUES.md) at that radius.

For the Hesse crop, squared radius $1.62$, the third Bonferroni bound on the cap union has signs $+,-,+$. In fact, a point belonging to $k\ge1$ caps contributes $k-\binom k2+\binom k3=1+\binom{k-1}3$. The triple term is a cost. We can retain the positive difference between the payment for it and its actual cost. The proof drops the nonnegative higher-multiplicity remainder. Hesse and the [exterior estimate](../../a39/README.md) suffice as external inputs.

## Angular search

Use the [signed kernels](SIGNED.md) on $I_0,I_2$, dividing the radial matrices in proportions $1/10$ and $9/10$. For fixed nominal counts $m_0=129,m_2=136$, the objective $G_0(m_0)+G_2(m_2)$ is linear in all matrix entries, all pair coefficients and both constant shifts. The positive matrix constraints need only the count endpoints. At sampled triples the [localized test](LOCALIZED.md) adds linear constraints for both extremal values of the inverse pair multiplicity. Therefore the search can be posed as a semidefinite program. I used Clarabel with nanounits for price and volume, with a small quadratic regularizer to stabilize the coefficients.

An initial sample can use sorted triples on a cosine grid containing the breakpoints, the cap boundaries and the intersections of the determinant-zero surface with pairs of these planes. Use the centering bound at single points when sampling. The close-to-equal triples around $(0.4693,0.4693,0.4693)$ and $(0.4569,0.4569,0.4569)$ and the shell-$s$ configurations $(1/2,1/2+\delta_s/2,1/2+\delta_s/2)$ are useful additional samples. Repeatedly add constraints at local maxima of the violation. A Bernstein subdivision with a depth cutoff also finds thin regions of violation near the Gram boundary. The last step is to round, shift the diagonal slightly as needed, and run the complete exact proof. Failure boxes give new samples if needed.

## Radial search

After the angular data are fixed, use the three functions $F_l$ of [the nested calculation](NESTED.md). Let $c,b_l$ be the tangent column and the three slopes, $C(c)$ the quadratic intercept, and $t_l$ three auxiliary scalars. Maximize
$$
 C(c)+\sum_l t_l
$$
subject to
$$
 t_l+b_l n\le F_l(n)
$$
for each allowed integer count $n$, and the linear radial tests
$$
 M(c^\top\phi(d)-D_s(d))+\sum_{l=s}^2(w_l+b_l)\ge\eta
$$
at sampled distances. A small positive $\eta$ reserves room for rounding and interpolation. Rescale $c$ using a Cholesky factor of $A_0$ so the quadratic part is a negative multiple of the identity. After solving, the actual code verifies the continuum of distances and takes the exact finite minima independently. This lets one reuse a single angular certificate on several count ranges by changing only the radial tangent.
