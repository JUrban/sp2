# Summing on triangles of unequal lengths

This is a sufficient criterion for a lattice packing upper bound. It imposes no gap on the squared lengths. The argument in [the earlier weighted bound](../star.md) reserved a separate budget for each class of vectors modulo twice the lattice. Here we share credit across three classes. The test for an individual pair of lines can fail even in a valid certificate.

## Setup

Normalize the lattice $L$ in dimension 16 to minimum one. A line will always mean a single pair $\{\pm x\}$ of nonzero vectors. Write $s_x=|x|^2$. Two distinct lines in one class modulo $2L$ have $s_x+s_y\ge4$, by considering their half-sum and half-difference. Take as $X$ **all** lines with $s_x<2$. Thus each nonzero class contains at most one element of $X$. Call lines in $X$ short, and others long.

Use $N=65535$. With $L_j$ the generalized Laguerre polynomial of index 7 and degree $j$, divided by its value at zero, define
\[
 P(v)=\sum_j z_j L_j(v), \qquad Q(v)=\sum_j (-1)^j z_j L_j(v),
 \qquad H(s)=2N e^{-8s}P(16s).
\]
Assume that $Q\ge0$ on $[0,\infty)$ and $Q(0)>0$. For a real vector $V(s)$ of functions on $[1,2]$ and positive semidefinite matrices
\[
 G_0=\begin{pmatrix}g&c^\top\\c&M_0\end{pmatrix},
 \qquad M_1,\ldots,M_p
\]
set
\[
 K(r,s,t)=\sum_{j=0}^p V(r)^\top M_j V(s)\frac{C^{7}_{2j}(t)}{C^{7}_{2j}(1)},\qquad
 D(r)=c^\top V(r)+K(r,r,1)/2,\qquad J(r)=H(r)+D(r).
\]
The following inequality holds with $t=|x\cdot y|/\sqrt{rs}$, $r=s_x,s=s_y$.
\[
 \sum_{\{x,y\}\subset X}K(r,s,t)+\sum_{x\in X} D(s_x)\ge -g/2.
 \tag{1}
\]
Indeed twice the left hand side plus $g$ is nonnegative by the spherical harmonic addition theorem applied to each block. The test vector in degree zero is $(1,\sum_x V(s_x))$.

## Conditions

Fix $0<\tau<1$ and nonnegative numbers $B,w_0,h$. Let $\rho$ take values in $[0,1]$ on $[2,\infty)$ and vanish above $2+\tau$. Take $w\ge0$ on $[2-\tau,2]$ and zero below. Assume for all $m\in\mathbb Z_{\ge0}$
\[
 m w_0-\binom m2 h\le B,\qquad
 J(a)+m w(a)-\binom m2 h\le B\quad(1\le a\le2),
 \qquad H(b)\le w_0\rho(b)\quad(b\ge2).                 \tag{2}
\]
The first condition need only hold for realizable counts of long lines with squared lengths at most $2+\tau$, and likewise for the second. If $\ell=(\tau/(2+\tau))^2<1/16$, it suffices to check up to $(16-16\ell)/(1-16\ell)$. In fact half-sums and half-differences give normalized absolute pairings at most $(s_x+s_y-4)/(2\sqrt{s_xs_y})\le\sqrt\ell$ for these lines in any one class. The Gram trace inequality yields the claim, which also applies after taking a subset.

For two distinct short lines consider the pair of output lines $x-y,x+y$, with sorted squared lengths
\[
 a=r+s-2\sqrt{rs}\,t,\qquad b=2(r+s)-a.
\]
Write $A(r,s,a)=K(r,s,(r+s-a)/(2\sqrt{rs}))$. The two further conditions are
\[
 A(r,s,a)+h\rho(a)\rho(b)\le0\qquad (1\le r,s\le2,\ 2\le a\le r+s), \tag{3}
\]
and
\[
 \sum_{\rm cyc}\big[A(r,s,a)+H(2(r+s)-a)-w(a)\rho(2(r+s)-a)\big]\le0
 \qquad(1\le r,s,a\le2),                                 \tag{4}
\]
where the three terms correspond to the three choices of the last argument. Using closed sets only makes these hypotheses stronger.

## Why the cyclic condition suffices

The map from unordered input pairs to unordered output pairs is injective, since taking half-sums and half-differences inverts it modulo order and signs. Outputs belong to the same nonzero class since $r+s<4$. Every pair in a class of squared lengths at most $2+\tau$ is an output, since its inverse has squared lengths summing to at most $2+\tau<3$. Furthermore, whenever $a<2$, the line of length squared $b$ occurs with a short line at most once, even if $b$ is arbitrarily large. This follows from injectivity and uniqueness of the short line in its class.

If $a<2$, the short lines $x,y,x-y$ are distinct after signing for the shorter difference. In particular a coincidence involving the third line would make one of the vectors twice another. They form a triangle with a signed zero sum. For each of its three pairs, the remaining line is the shorter output, since its squared length is less than two and the other output then has squared length above two. Hence the input pairs with $a<2$ split into groups of three **without any choice of grouping**. By (4) their total $K$ cost plus all the corresponding $H(b)$ values is at most the sum of their $w(a)\rho(b)$ values. The three pairs can transfer cost between distinct classes, so this summation takes place before imposing the class budgets.

The remaining input pairs, with $a\ge2$, contribute at most $-h\rho(a)\rho(b)$ by (3). In each nonzero class retain each long line of squared length $b\le2+\tau$ independently with probability $\rho(b)$, and write $m$ for the number retained. If the class has no short line, we can bound the long $H$ terms by (2). The joint bound on the resulting terms in this class is $\mathbb E[mw_0-\binom m2h]$. If it has a short line of squared length $a$, every long line through $2+\tau$ has already participated in (4), and the class contributes at most $J(a)+\mathbb E[mw(a)-\binom m2h]$. Other long lines unaccounted for have $H\le0$, including every line of the zero class. These expectations just encode finite polynomial inequalities. Thus
\[
 \sum_{\rm lines} H(s_x)+\sum_{\{x,y\}\subset X}K(r,s,t)+\sum_{x\in X}D(s_x)\le NB .
\]

Combining with (1) gives the upper bound $P(0)+B+g/(2N)$ on $\sum_{x\in L}e^{-8s_x}P(16s_x)$. The Fourier transform of the summand at $y$ is $(\pi/8)^8 e^{-\pi^2s_y/8}Q(\pi^2s_y/4)$ with the $2\pi$ convention. By Poisson summation the lattice packing density is at most
\[
 \boxed{\dfrac{256}{8!\,Q(0)}\left(P(0)+B+\dfrac{g}{2N}\right)} .
\]
