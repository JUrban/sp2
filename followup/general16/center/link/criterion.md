# Counting triangles through an interval of heights

This is an additional inequality for the [centered lattice](../README.md) of two translates. Here divide all vectors of the centered lattice by two, keep the same parity label, and use an axis $e$ parallel to the shift. Assume $0<\beta<1$. Put $\rho=1-\beta/4$, $r_i=1-i\beta/4$ and $u(x)=|x|^2-r_i$ on label $i$. Thus $u\ge0$, and $|x\cdot e|\le u(x)/\sqrt\beta$ for odd $x$. Count unoriented lines $\{\pm x\}$ once, never using the zero vector. A triangle consists of three distinct such lines with representatives summing to zero. Write $T$ for the sum of their three values of $u$.

Choose $a>0$, $0<d\le\min(1/10,a\sqrt\beta)$. Let $B(h)$ be any nonnegative function for $h\ge0$ with $B\ge1$ on $[0,a]\cup[2a,\infty)$. Only use $d,\beta$ for which
\[
 c=1-\frac{\rho-d^2}{3/2+d},\qquad c^2<3/17.
\]
Define
\[
 M=\left\lfloor\frac{1-c^2}{3/(15\cdot17)-c^2/15}\right\rfloor.
\]
For every nonnegative nonincreasing $W$ vanishing on $[d,\infty)$,
\[
 \sum_{\text{triangles}} W(T)
 \ \le\ M \sum_{x\ \mathrm{even}} W(u(x))B(|x\cdot e|).
\]

## Height test

Every contributing triangle contains a marked even line with absolute height outside $(a,2a)$. For two odd lines and one even this follows by adding the height bounds on the odd lines. For three even lines the heights sum to zero. Three numbers with absolute values in $(a,2a)$ cannot sum to zero. In either case $W(T)$ is bounded by the contribution on the right before multiplication by $M$. A variant for just the triangles of two odd lines and one even requires $B\ge1$ only on $[0,a]$.

## How many triangles at an even line?

Fix the representative $x$ of the even line and choose $y,z$ with $x+y+z=0$. The latter two have the same label. Project $(y-z)/2=y+x/2$ perpendicular to $x$ to get $p$ defined up to sign. Before projection the squared length lies in
\[
 [\rho-(1+d)/4,\ 1+d/2-1/4]
\]
and the absolute component along $x$ is $||y|^2-|z|^2|/(2|x|)\le d/2$. Thus $p\ne0$. For distinct triangles the difference before projection of **either** choice of signs is a nonzero lattice vector, so its squared length is at least $\rho$. After projection it is at least $\rho-d^2$. In particular the normalized projections give distinct lines with absolute inner products at most $c$. Indeed the upper bound
\[
 \frac{r+s-\rho+d^2}{2\sqrt{rs}}
\]
is increasing separately in the two projected squared lengths $r,s$ in the stated ranges, since their difference is smaller than $\rho-d^2$.

Now sum $f(t)=t^2(t^2-c^2)$ over all ordered pairs of normalized projections, choosing either orientation on each line. The off-diagonal terms are nonpositive. In dimension fifteen the constant harmonic coefficient is $3/(15\cdot17)-c^2/15$. The degree-four coefficient is positive, as is the degree-two coefficient since $6/19>c^2$. The addition theorem bounds the number of lines by $M$. This also proves the claimed triangle inequality after summing at marked lines.

## Purpose

A numerical solution near $\beta=.003364$ places most short even lines at absolute heights near .29 and assigns a great many triangles to much lower heights. Taking $a=.20$ and $d=.011$ tests whether these two statistics can occur together. The test is linear in the single-line and triangle measures. Its effect on the optimized bound remains to be determined.
