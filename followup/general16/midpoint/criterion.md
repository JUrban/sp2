# A pair of Fourier fields for a general packing

This is a sufficient criterion. The numerical fit, multivariate sign checks and final bound are separate issues.

Use centers in $\mathbb R^{16}$ with mutual separation at least two. Write $r=|x-y|^2/4$ for the parameter of a pair of centers. Fix $1<R<T<2$. As in the [original criterion](../../solo16/universal/criterion.md) call neighbors short when $r<T$ and put $N=65535$. Suppose at each center we have
\[
  g/2+\sum_i D(r_i)+
      \sum_{i<j} w(r_i)w(r_j)L(r_i,r_j,d_{ij})\ge0
\]
where $i,j$ are the short neighbors and $d_{ij}$ is the parameter of the pair $ij$. We have absorbed the change of variables to cosine and normalized radii into $L$. Use $0\le w\le1$. For a long edge $d\ge T$ take any shares $S(r,s,d)\ge0$ summing to at most one over short common neighbors, as in the original criterion.

Use three real radial Schwartz functions $A,B,C$, **all evaluated below at physical squared distance**. With $K=(\pi/2)^8$ set $a=\widehat A(0)/K$, $b=\widehat B(0)/K$, $c=\widehat C(0)/K$. Require the Fourier matrix with diagonal $\widehat A,\widehat C$ and off-diagonal $\widehat B$ to be positive semidefinite at every frequency. In particular $c\ge0$. Fix $\rho>0$, any real $m$, and a bounded nonnegative function $\phi(r)$ vanishing for $r\ge R$.

## Tests

1. Require $A(4d)\le0$ for $d\ge T$, $C(U)\le0$ for $U\ge4-2R$ and $B(U)\le0$ for $U\ge 2(1+T)-R$.
2. Require for $1\le r<T$
\[
 D(r)+N\big[A(4r)+2\phi(r)B(r)+\tfrac12\phi(r)^2 C(0)
                  -\rho\phi(r)(b+mc)\big]\le0 .
\]
3. For each triangle of centers with parameters $r,s,d$ let
\[
 F(r,s,d)=w(r)w(s)L(r,s,d)+
  2N\big[\phi(r)\phi(s) C(d)+\phi(d) B(2(r+s)-d)\big]
\]
where the $L$ term is omitted unless both $r,s$ are short. If all sides are short, require $\sum_{\rm cyc} F(r,s,d)\le0$. If only $d$ is long, require
\[
 \sum_{\rm cyc} F(r,s,d)+2Nw(r)w(s)S(r,s,d) A(4d)\le0.
\]
4. Finally require
\[
              A(0)+g/(2N)+\rho m^2 c<\rho a.
\]

Then the upper packing density is at most $256\rho/8!$.

## Proof

As before it suffices to treat a periodic packing, say with number density $\lambda$. Suppose $\lambda K\ge\rho$. Put unit masses at the centers in the first field. In the second put mass $\phi(r)$ at the midpoint of each **unordered** edge. Let $n$ be the total second mass per center, so $2n$ is the average sum of $\phi$ on incident edges. Use the same periods for both fields. Sum the matrix interaction between all ordered pairs of masses, including self terms, normalized per center. Poisson summation and positivity at nonzero frequencies give the lower bound
\[
 \lambda K(a+2nb+n^2c)\ \ge\ \rho(a+2nb+n^2c)
 \ \ge\ \rho(a+2n(b+mc)-m^2c).
\]
Indeed the zero-frequency bracket is nonnegative, and the last loss is $\rho(n-m)^2c$.

Subtract the linear term in $n$ from both sides, multiply by $N$ and add the averaged nonnegative local expression to the left. Its constant and the center self term cost $g/2+NA(0)$. For an unordered short edge, the center pair in both orders, the two endpoints against its midpoint in both orders, the midpoint self term, the two $D$ terms and the subtracted linear contribution give twice the expression in test 2.

For disjoint edges of parameters $r,s<R$, the average of the four squared distances between endpoints on opposite edges equals the squared midpoint distance plus $r+s$. Thus their midpoint interaction is nonpositive. For edges sharing an endpoint the squared distance between midpoints equals the parameter of the third edge. The squared distance from a center to the midpoint of the opposite edge $d$ of a triangle is $2(r+s)-d$. All remaining charges involving midpoints are therefore in test 3. If at least two sides are long, there is at most one midpoint of nonzero mass and its interaction with the third vertex is nonpositive by test 1. The share charged to each long edge sums to at most its available fraction one, since $w(r)w(s)\le1$. All other center interactions are nonpositive. These counts can be done modulo periods with multiplicities, or first in large boxes by absolute convergence. We have proved
\[
              \rho(a-m^2 c)\le g/(2N)+A(0),
\]
contradicting test 4.

## Coordinates for a search

Use the normalized dimension-16 Laguerre basis $L_j^7(v)/\binom{7+j}{7}$ from the original criterion. For each polynomial $P_i$ write $Q_i$ for the same expansion with odd coefficients negated. Use $a=1$. Fix $k,\eta>0$, $\theta=4/k$, $h=8k/(4+k)$, $\delta=(1+\theta)/2$ and set
\[
 A(U)=e^{-2U}P_A(4U),\quad
 B(U)=\eta (h^2/(4k))^4 e^{-hU/2}P_B(hU),\quad
 C(U)=\eta^2e^{-kU/2}P_C(kU).
\]
At $t=\pi^2|\xi|^2$ the Fourier matrix divided by $K$ is the congruence by $\operatorname{diag}(e^{-t/4},\eta\theta^4 e^{-\theta t/4})$ of
\[
 \begin{pmatrix} Q_A(t)&Q_B(\delta t)\\ Q_B(\delta t)&Q_C(\theta t)\end{pmatrix}.
\]
Thus only polynomial positivity on rays is required. The normalization is $Q_A(0)=1$. All tests for fixed geometric and Gaussian parameters, $\rho,m$, are convex in the kernel coefficients.

For $w(r)=(T-r)/(T-1)$ take $\phi(r)=((R-r)_+/(R-1))^l$ with integer $l\ge1$. In the short triangle test sort $r\le s\le d$ and divide by $w(r)w(s)$ as in the original criterion. In the $B$ terms only, one may replace that divisor by $\max(w(r)w(s),1/4)$. Indeed whenever $w(r)w(s)<1/4$, $w(s)<1/2$, so the other two parameters sum to at least $1+T$ if the positive mass is on $r$. If mass is on a different side we also need $s<R$, impossible when $R\le(1+T)/2$, which we assume for this simplification. In the long test both $B$ terms are nonpositive. When dividing by $w(r)w(s)$ we can discard the reciprocal factor corresponding to the other short edge on each such term. These changes strengthen the tests and keep their values bounded at the cutoff.
## Retaining more of the center-to-midpoint terms

A flexible version used in the search replaces the lower cutoff for the sign of $B$ by
\[
           4T-R-4(T-1)\epsilon,\qquad 0<\epsilon\le1/2.
\]
Use the preceding $w$, set $w_0=(T-R)/(T-1)$ and still take $R\le(1+T)/2$. The new cutoff suffices in test 1 because its only direct use in the proof is for triangles with at least two long sides. In those triangles the argument of $B$ is at least $4T-R$.

* For short triangles replace the divisor $w(r)w(s)$ in the $B$ terms by $\max(w(r)w(s),w_0\epsilon)$. When $w(r)w(s)<w_0\epsilon$, both $s$ and $d$ are outside the support since $w_0\ge1/2$ and $r\le s\le d$. If $\phi(r)>0$, then $w(r)\ge w_0$ and $w(d)\le w(s)<\epsilon$. So $2(s+d)-r>4T-R-4(T-1)\epsilon$.
* For a long opposite edge $d$, the term with mass on $r$ may use divisor $w(r)\max(w(s),2\epsilon)$. Indeed $w(s)<2\epsilon$ implies $2(s+d)-r>4T-R-4(T-1)\epsilon$ for positive mass. Use the other divisor with $r,s$ exchanged for mass on $s$.

In both cases only a nonpositive term has its magnitude reduced.
