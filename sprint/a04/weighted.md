# Extending the packet bound to all nonnegative weights

This note uses the notation of `../lead/exponent/arc.md`, including its two-copy inequality, derived from the positive-definiteness of the Gaussian. The argument avoids a dependence on the total number of weights or the number of scales they occupy. It uses no restrictions on the number of points.

Let $X_i$ be a finite family in dimension $2m$ and write $K_z(v)=\exp(-\pi z\|v\|^2)$. Let $M\ge1$ control the real Gaussian quadratic forms on all nonnegative weights,
$$
 E_c(u):=\sum_{i,j} u_i u_j K_c(X_i-X_j)\le M(1+c^{-m})\|u\|_2^2\quad(c>0).
$$
For $z=a+ib$ on the unit circle with $a>0$, $D=b/a\ge 2+\sqrt5$ and $a\ge1/100$, we have
$$
 [2(1-b)]^{m/2}|E_z(u)|\le (200m+30)M\|u\|_2^2\quad(m\ge1).
$$
We will also give the version needed on an infinite half-strip, avoiding the lower bound on $a$.

## Two classes on the unit circle

Take nonempty subsets $I,J$ with $|I|\ge|J|$, and weights on each class varying by a factor of at most two within that class. Define
$$
 S_{IJ}(z)=\sum_{i\in I,j\in J} u_i u_j K_z(X_i-X_j).
$$
Use the packets $F,H$ from the lead proof with $F$ indexed by $J$ without weights and $H$ indexed by $I^2$ with coefficients $c_{ik}$ multiplied by $u_i u_k$. The overlap and Cauchy–Schwarz give
$$
 (2a)^m |S_{IJ}|^2\le \|u_J\|_2^2\|F\|_2\|H\|_2.
$$
Indeed, the sum of squared moduli over $j\in J$ on the overlap side is $\sum_{j\in J}|\sum_{i\in I}u_i K_z(X_i-X_j)|^2$. The same norm bounds as in the lead proof hold with $|J|$ in place of $N$ for $F$, and $\|u_I\|_4^4$ in place of $N$ for $H$. For the latter, use $r_i^2=\sum_{k\in I}u_i^2u_k^2 c_{ik}^2$, hence $\sum_i r_i^2=E_\ell(u_I^2)\le 2M\ell^{-m}\|u_I\|_4^4$ for $\ell=(1-b)/a$. Therefore
$$
 [2(1-b)]^{m/2}|S_{IJ}|\le
 2M\|u_J\|_2 |J|^{1/4}\|u_I\|_4
 \le 2\sqrt2 M\|u_I\|_2\|u_J\|_2.
$$
Here $\|u_I\|_4^4\le(4/|I|)\|u_I\|_2^4$. Symmetry gives this final estimate for every pair of classes including identical classes.

## Dyadic decomposition and summation

Discard zero entries and group the others into classes $I_k=\{i:2^k<u_i\le 2^{k+1}\}$, $k\in\mathbb Z$. For all $|k-l|\le L=\lceil20m\rceil$, sum the two-class estimate using $\sum_k\|u_{I_k}\|_2\|u_{I_{k+j}}\|_2\le\|u\|_2^2$ for each shift $j$. For $k>l+L$ the product $u_i u_j$ is at most $2^{-L}u_i^2$ on the corresponding ordered pair. By Tanaka's shifted bound (Lemma 2.1 with the scale kept),
$$
 \sup_p\sum_j K_a(X_j-p)\le M(1+(2/a)^m).
$$
Indeed take $v_j=K_{a/2}(X_j-p)$ and expand $E_{a/2}(v)$, using $e^x\ge1+x$ and the nonnegative squared norm of $\sum_j v_j^2(X_j-p)$ to get $E_{a/2}(v)\ge (\sum_j v_j^2)^2$. Hence after multiplication by $[2(1-b)]^{m/2}$ the total for far classes in both orientations costs at most
$$
 2^{1-L} M\|u\|_2^2 [2(1-b)]^{m/2}(1+(2/a)^m)
 \le 2^{2-L} (2\sqrt2)^m M \|u\|_2^2,
$$
since $2(1-b)=2a^2/(1+b)$. In particular **the asserted estimate holds even without the lower bound on $a$**. Adding both contributions gives the result.

## Consequences

The half-strip argument now works unchanged on $w=x+iy$, $x\ge 4.295$, $0\le y\le1/2$, for the normalized function
$$
 \frac{w^{-m} E_{i+1/w}(u)}{(200m+30)M\|u\|_2^2}.
$$
The trivial lower-edge and left-edge bounds follow from $E_a$, and the far-right bound from $|E_z|\le N\|u\|_2^2$. Subtracting the diagonal costs $a^m\|u\|_2^2$ after multiplication by $a^m$. For a weighted family normalized by $\sup_{t>0}t^m(E_t(u)-1)=1$ and $\|u\|_2=1$, the crossing pair in Tanaka Proposition 3.2 satisfies all the hypotheses used in Peng–Wu §§3–7. The uniform upper bound $M\le e^{\delta m}$ follows for any fixed $\delta>0$ with $q e^\delta>2/\pi$ by applying the fixed-gap exclusion to any other real weights violating it.

The separate note [tilted.md](tilted.md) shows how the tilt gives strict one-sided exclusion in this weighted class.
