# The diagonal problem

The off-diagonal example [here](cyclic.pdf) with one negative eigenvalue suggested the following exact comparison, even among nonpolynomial kernels. Assume $K$ is real, jointly orthogonally invariant, symmetric, square integrable, cyclic in the two displacements and preserves Hermite degrees. If nonzero it has at least **seventeen negative and seventeen positive** eigenvalues on $\mathbb R^{16}$. The first bound is attained by the linear cyclic polynomial times the Gaussian. Here is the proposed proof to develop.

1. Project onto all polynomials of degree at most $k$ times the symmetric triangle Gaussian. These spaces carry the triangle permutations unitarily and are preserved by the oscillator difference. Thus projection preserves all hypotheses. The projected diagonal spaces grow by one dimension in each odd degree in the squared lengths. Use angular Mehler differentiation to generate a basis.
2. Write $\lambda_{nj}$ for the Hermite eigenvalues at radial and angular degrees $(n,j)$. On every projection and then in the limit they are given by a linear functional on the polynomials $C_{nj}(X)$. Write $\mu_n=L(X^n)$. Then
$$\begin{aligned}
\lambda_{n0}&=n\mu_{n-1}-(n+8)\mu_n,\\
4\lambda_{n1}&=n\mu_{n-1}-\mu_n-(n+9)\mu_{n+1},\\
15\lambda_{n2}&=n\mu_{n-1}+5\mu_n+5\mu_{n+1}-(n+10)\mu_{n+2}.
\end{aligned}$$
Compactness and the first recurrence force $\mu_n\to0$. If all the degree-two angular tests are nonnegative then no three consecutive moments can be strictly negative, since the right side for $\mu_{n+2}$ is a convex combination. In particular at least one radial entry is negative, or all moments vanish.
3. Suppose all the angular entries for $j=1,2$ are nonnegative. Then $\mu_1\le-\mu_0/9$. If $\mu_0<0$ then $\mu_2,\mu_3,\mu_4<0$ in succession from $j=2$. If $\mu_0=0$ the two recurrences force all moments zero. For $\mu_0=1$, write $a=\mu_1$, $b=\mu_2$, $c=\mu_3$, $d=\mu_4$, $e=\mu_5$, $f=\mu_6$, $g=\mu_7$. We have
$$
a\le-1/9,\quad10b\le1-a,\quad11c\le2a-b,\quad12d\le2a+5b+5c.
$$
Thus $132d\le32a+50b\le27a+5\le2$. By combining five times the $j=1$ inequality with the $j=2$ inequality for the same last moment,
$$
78e\le3b+25c\le(8b+50a)/11\le-14/33.
$$
Also $13e\le4c-d$, so $182f\le72c+60d\le97c+10a+25b\le(304a+178b)/11<0$. Finally $90g\le5d+35e<0$. Thus $e,f,g$ are all strictly negative. Contradiction.

The signs above use only the equations for $j=1$ through a few rows. Check the generating family, rank problem and rational arithmetic before treating this as proved.
