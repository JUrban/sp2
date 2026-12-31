# December 31, 13:54 UTC · An integer upper bound in the accepted lattice

The [all-ranks grid result](../layers/slice/grids.pdf) covers the power-of-four determinants. To remove the grid assumption, use the integrality of a bound on the reciprocal of the occupied fraction.

## Even cosets

In an even lattice of covolume $V$ the [modular pair](../../../../solo16/modular.pdf) and Poisson summation give at least $512/V-32$ roots. Some component has Coxeter number at least $32/V-2$. In that component a vacancy can have at most twice its rank in occupied root neighbors. This bounds the fraction by $1/(1+h/2)$ for Coxeter number $h$. If $h$ is odd the component is $A_{h-1}$, with a clique of size $h$ on the roots and zero. Thus in all cases the occupied fraction is at most
$$ 1/\lceil16/V\rceil. $$
This rounding gives room for the rejected labels, unless an even lattice has the precise covolume for an equality pattern or something very close to it.

## Both parity cases

Let $M$ be the difference lattice, $2r$ the binary rank of twice the product on $M/2M$. Write $H$ for the radical, $H_0$ for its subspace of even squared norm and $s$ for the codimension zero or one. Let $K$ be the even lattice over $H_0$. Use
$$
     d=(2^r\operatorname{covol} M)^2,\quad
     \Delta=4^s d,\quad
     C=\operatorname{covol} K=2^r\sqrt{\Delta}.
$$
The normalized determinant $\Delta$ is an integer zero or one modulo four. On $H_0$ the ordinary product has binary rank at least $16-2r-2\lfloor \nu_2(\Delta)/2\rfloor$. For a label $i$ modulo $K$ use $k_i$ from [the occupancy paper](../pivot.pdf) and let $l_i$ measure the codimension of the affine span of the lifts modulo $2M$ in this coset. Then the fraction $f_i$ of sites occupied within the label is at most $2^{-k_i-l_i}$. The mixed difference of four cross distances forces the lift directions to be orthogonal on adjacent labels. Thus $l_i+l_j$ is at least the rank above. Set $a=2^{-\max(0,8-r-\lfloor\nu_2(\Delta)/2\rfloor)}$.

Use the [modified order](../layers/remaining.pdf) by increasing $\kappa_i=k_i+l_i/2$. Group prices $x=2^{\kappa_j-\kappa_i-1}\ge1/2$ now incur at most $a/(4x)$ in mass, or $(3+s)a/(8x)$ initially. A representative sees accepted mass at most $ax$, or all accepted mass with $F\le2ax$ for a constant incidence column.

## Repeat the root bound after restriction

The accepted labels project into a totally isotropic space of dimension at most $r$. Avoiding $j$ representatives leaves affine dimension at most $r-j$ or the empty set. All sites there are in a translate of an even sublattice of covolume at least $C/2^{r-j}$ and index over $K$ a power of two. Thus their combined mass in our units is at most
$$
     B_j=\min\left((3/2)^{r-j},
     \frac{2^{r-j}}{\lceil 16/(2^j\sqrt\Delta)\rceil}\right)
$$
by monotonicity on powers of two. Use zero if $j>r$. Most cases close immediately from $B_0$. For the few remaining pairs $(r,\Delta)$ use the initial two or three prices. The first numerical search passed. Seek an exact proof with a short table or check. Keep track of a possible strict gap for every $\Delta$ outside powers of four.
