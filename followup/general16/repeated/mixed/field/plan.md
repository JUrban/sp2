# Finite fields and the remaining mixed denominators

At a fixed binary projection in a unimodular grid the odd labels have a quadratic form. A common prime denominator and an even split form give a new simplification. On a given projection there are at most the square root of the group order in labels.

## Why

Let $Q$ be split on $G=\mathbb F_q^{2r}$ and $g=q^r$. For $A\subseteq G$ put $N=|A|$, $w(t)$ the distance counts and $z(t)$ the Fourier energy on each dual sphere divided by $g$. They have masses $N^2$ and $gN$. Their additive Fourier transforms are related at nonzero frequencies by $k\mapsto-1/k$, an orthogonal involution $T$ fixing the value at zero and inverting dilations. Thus $Tw=z+N(N-g)/q$. In particular if $N>g$ then $Tw$ is strictly positive. For any nonzero $a$, the inner product of $w$ with $w(a\,\cdot)$ off zero equals the corresponding inner product for $Tw$ with inverted dilation. This proves representation of *every* ratio and a quantitative lower bound. If $N=g$ and a ratio is absent, apply Galois to the support of $z$ over a prime field. A two-class multiplicative Fourier argument should give the exact distance distribution. This improves the constant in [Iosevich, Koh and Rakhmonov, Corollary 1.7(i)](https://arxiv.org/pdf/2301.12021#page=4) for split quadratic forms.

The nonsplit sign changes the formula to $Tw=N(N+g)/q-z$. The same identity gives threshold $g(q+1)/(q-1+2q/g)$. At $r=1$ this is $g$. For $q$ prime and an allowed half-interval other than a square class, equality in dimension two should be impossible. Project a size $g$ set along an isotropic line in higher nonsplit dimension, one affine perpendicular layer at a time. If each projection has fewer than $g/q$ points there are at least $2q$ nontrivial ordered pairs per singular direction. The total exceeds the spectral upper bound for zero distances. This would give a strict bound for these sets in all nonsplit even dimensions at primes at least five. The exception at three matters. I found an 11-point example in the nonsplit four-space over the field of three elements, larger than nine.

## Application in dimension sixteen

At any binary projection in the split prime case the estimate per exterior projection in the [odd planes proof](../planes/planes.pdf) improves from 3 to 1 times the available fraction. For the selected integral row with $g$ labels write $v_i=g F_i$. Every exterior label $y$ is compatible with a single affine hyperplane $H_y$ of the row. For any part $A$ of the row the dimension inequalities should give
$$
 \sum_y D_y \sum_{i\in A\setminus H_y}(v_i-1/2)_+/g\le |A|/(2g).
$$
A violation needs exterior mass above $0.096$, so has a hyperplane carrying large mass. Combine this with the price on index $p$ layers of the grid. For $p\ge7$ the capacity already looks small enough. Handle three and five by the overlap of large layers and by applying the estimate to a smaller flag of layers. Keep the remaining determinant cases separate.
