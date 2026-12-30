# Trading early Fourier samples for physical ones

04:50 UTC. The expected nullity for vanishing from $n=N$ in physical space and $k=M$ for both reciprocal data is
\[
  \max(0,N+2M-1-d/4) \qquad(N,M\ge0).
\]
Expect surjectivity on arbitrary rapid data in the positive and zero cases (before taking the maximum) and cokernel of the opposite dimension when negative.

For $M\le l$ put $r=l-M$. The new $2r$ rows $k=l-1,\ldots,M$ applied to the raw physical basis $A_n$ are, after removal of the cusp prefactor $(-i\zeta)^{-\nu}D(z)m(z)$, coefficients in $H$ of
\[
    1,H,\ldots,H^{r-1},\qquad B,HB,\ldots,H^{r-1}B
\]
up to an invertible row operation. Indeed the missing Fourier values and derivatives are $4\pi$ times the coefficients of $\pi y$ and $1$ in the Laurent principal part of the seed at height $y$. Expansion of $1/(h(iy)-H)$ is triangular in $H$. When $e=1$ the residue row adds $g=(B+2)/(H+4)$. Here
\[
 g=2\int_0^1\frac{du}{4+(1-u^2)H},\qquad
 B=2H\int_0^1\frac{u^2\,du}{4+(1-u^2)H}.
\]
Test on $n=1,\ldots,2r+e$. The prefactor and $H$ start with nonzero linear terms in the nome at the physical cusp, so one just needs the Taylor matrix through order $2r+e-1$ in $H$. Remove the polynomial rows. For $e=0$ the rest is a positive definite moment matrix for the $u^2\,du$ weight (up to signs and reversed rows). For $e=1$ replace the last $r+1$ rows by $g,Hg,\ldots,H^r g$, obtaining the positive definite moment matrix with weight $du$. This proves invertibility. It gives the critical split $N=1+e+2r$ by solving for the first $N-1$ raw coefficients, including the equation on the residue so the later physical values stay unchanged. For smaller $N$ some samples are redundant, for larger $N$ some are free.

For $M>l$ use the basic split and remove excess reciprocal rows freely. To include physical $n=0$, the horizontal join at infinity contributes to $F_z(0)-W_z(0)$ the term
\[
   -2^{2-e}\pi D(z)m(z)/H=-(ab)^l(a+b)^e/2^e
\]
in addition to the residue $eT(z)$. At infinity this is $q^l$ times a unit. For $e=1$ the independent residue $T$ starts with a nonzero $q^l\log q$ term. Thus at $k=l$ the two reciprocal coefficients freely produce the low physical values at zero and, when $e=1$, square two. This includes the split $N=0,M=l+1$ with $e=1$.

For unrestricted even functions on $\mathbb R^d$, the degree $2j$ summand contributes this same nullity with $d/4$ replaced by $d/4+j$, multiplied by the dimension of that harmonic space. In particular eventual vanishing of the three spherical samples forces a finite harmonic expansion. At $d=16,N=M=2$ only a single radial term survives.
