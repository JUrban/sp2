# Removing the small-angle hypothesis

Use the full class of matrix quotients from [the matrix proof](matrix.md).
Let $p$ count ambient rows, $n\ge2p+5$ and $\delta=1-q$.
For an absolute constant $C$ and large $n$ we obtain
$$
 \boxed{\quad
 \log P+\frac{n-1}{2}\log(\delta/2)
 \ge -n\Lambda+\alpha(\pi^2 n/6)^{1/3}
 -C\left(p\log(en/p)+(\log n)^2\right).\quad} \tag{1}
$$
This holds with no size, separation, small-angle or multiplicity
assumptions on the data. In particular every $p=o(n)$ gives an
asymptotic obstruction at the exponent $\Lambda$. For
$p\log(en/p)=o(n^{1/3})$ it also gives the Airy correction.
Here and throughout the obstruction refers to the numerical value
of this proof method, not to the optimal density of packings.

## Latitude

If $\delta\ge p/n$, use (1) of [the Airy estimate](lower.md)
with $m=n-2p-1$ and the extension in [the matrix proof](matrix.md).
Passing from exponent $m/2$ to $(n-1)/2$ costs at most
$p\log(2n/p)$. We can assume $p\le n/4$, since (1) is then the only
range requiring a sublinear error. For larger $p$ the elementary
bound at the end of this note suffices.

Suppose $\delta<p/n$. Set
$$
 a=\delta n/(2p)<1/2,\qquad
 o=\sqrt{a}\,o'+\sqrt{1-a}\,z,
$$
where $o',z$ are orthogonal unit vectors. Restrict the ambient group
to $G'=SO(n-1)$ fixing $z$. Its stabilizer $H'$ of $o'$ inside
$G'$ also fixes $o$. Thus $\Phi$ remains an intertwiner over $H'$.
By the orthogonal branching rule the restricted modules still have
at most $p$ ambient and $p-1$ stabilizer rows. They can have large
multiplicities, which are allowed by the matrix theorem.
Write $P',q'$ for their quotient in dimension $n-1$.
For $g\in G'$ we have
$t=1-a+a t'$ with $t'=\langle o',g o'\rangle$.

Write $Y=1-t$ under probability measure $A(t)\,dg/N$ in the
original dimension. Its mean is $\delta$. Let
$c_n=\Gamma(n/2)/(\sqrt{\pi}\Gamma((n-1)/2))$.
The density of $t$ under Haar probability on the original group is
$c_n(1-t^2)^{(n-3)/2}$. Changing from $t'$ to $Y=a(1-t')$ therefore gives
$$
 \frac{P}{P'}=a^{-(n-2)/2}\frac{c_{n-1}}{\sqrt2 c_n}
             \mathbb E w(Y),\qquad
 1-q'=\frac{\mathbb E[Y w(Y)]}{a\mathbb E w(Y)},
\qquad
 w(y)=\frac{(1-y/(2a))_+^{(n-4)/2}}
              {\sqrt{y}\,(1-y/2)^{(n-3)/2}} .
$$
Here $P/P'=N'/N$ since the diagonal value is unchanged.
The function $w$ is nonincreasing by its log derivative for
$0<y<2a$, so opposite monotonicity gives $1-q'\le\delta/a$.
Also $w$ dominates $y^{-1/2}(1-y/(2a))_+^{(n-4)/2}$,
a convex function since both factors are nonnegative, convex and
nonincreasing. Jensen gives
$\mathbb E w\ge\delta^{-1/2}(1-p/n)^{(n-4)/2}$.
Putting $m'=n-2p-2$ yields the exact comparison
$$
 P'\left(\frac{1-q'}2\right)^{m'/2}
 \le P\left(\frac{\delta}2\right)^{(n-1)/2}
       \frac{2 c_n}{c_{n-1}}(n/p)^p(1-p/n)^{-(n-4)/2}. \tag{2}
$$
The extra factor in logs is $O(p\log(en/p))$. Apply the matrix
theorem in the smaller dimension. For $p\le n/4$, $m,m'\asymp n$,
the log binomials are $O(p\log(en/p))$, and replacing the leading
and Airy terms by the ones in (1) costs $O(p)$. This proves (1).

For $p>n/4$, use $A(t)\le A(1)$ by Hilbert–Schmidt Cauchy–Schwarz
on the positive matrix $\Phi\Phi^*$ and its orthogonal conjugate.
At least half the mass has $Y\le2\delta$. Since the Haar density
there is at most $c_n(2Y)^{(n-3)/2}$, integration gives
$P(\delta/2)^{(n-1)/2}\ge\exp(-O(n))$. This proves the remaining
range with a larger absolute constant.

## Projection prefactor

The power $(n-1)/2$ matters if the angle tends to zero extremely fast.
For an arbitrary threshold $-1<s<q$ the ordinary projected graph bound
is
$$
 \mathcal B=\frac{1-s}{q-s} P
 \frac{((1-s)/2)^{n/2}}{1-\max(0,2s-1)^n}.
$$
The denominator is at most $\min(1,2n(1-s))\le\sqrt{2n(1-s)}$.
Consequently
$\mathcal B\ge (2\sqrt n)^{-1}P(\delta/2)^{(n-1)/2}$.
Thus (1) applies to the actual annular projection objective after
adjusting the constant. It also applies to the fixed radial factor
of [the earlier construction](../blocks.md) with its spectral cap
$q<0.95$. By the matrix proof this includes the mixed minimum
quotient used in [the upper construction](mixture.md).
If $p=O((\log n)^2)$, the annular objective is therefore bounded
below by
$$
 -n\Lambda+\alpha(\pi^2 n/6)^{1/3}-O((\log n)^3)
$$
in natural logs, uniformly over all labels, trial vectors,
stabilizer sets and thresholds. The single-type construction in
[upper.md](upper.md) attains this precision. The mixed construction
in [mixture.md](mixture.md) achieves the smaller upper error
$O((\log n)^2)$.
