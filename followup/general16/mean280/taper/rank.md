# Sharp directional bound by a random subset

[How the inequality is used in three-point bounds](directions.md) · [Unweighted directions](../../angular/tilt/README.md)

**Theorem.** Let $d\ge8$, $p=d-1$, and $u_1,\ldots,u_n$ be unit
vectors of $\mathbb R^d$ with weights $0<w_i\le1$. Write
$a_i=1-w_i$ and $b_i=\sqrt{1+a_i/p}$. Suppose
$$
 2u_i\cdot u_j\le b_i b_j\quad(i\ne j).
 \tag{1}
$$
For every vector $v$ and $L=|v|^2/2$ we have
$$
 \sum_i w_i\left(((v\cdot u_i)_+)^2-L\right)_+\le L.
 \tag{2}
$$

In a packing of unit balls take directions to the other centers at
squared distances $4+x_i$ from one center. Give them weights
$(1-x_i/h)_+$, discarding zeros. Then (2) holds if $0<h\le4/(d-1)$.
This range is best possible. In dimension sixteen the endpoint is
$h=4/15$.

Indeed, by separation and $(4+x_i)(4+x_j)\ge16+4(x_i+x_j)$,
$$
 2u_i\cdot u_j\le\sqrt{1+(x_i+x_j)/4}\le b_i b_j.
$$
For sharpness take $d$ neighbors, all at squared radius $4+x$, at
mutual distance two. The directions have constant off-diagonal
product $1-2/(4+x)$, giving a positive definite Gram matrix.
Take $|v|=\sqrt2$ along their sum. The left side of (2) is
$$
 (1-x/h)\left(1+\frac{(d-1)x}{4+x}\right).
$$
Its right derivative at zero is positive for $h>4/(d-1)$.

## The cost of exceeding the dimension

We may take $|v|=\sqrt2$, and retain only contributors $z_i=v\cdot
u_i>1$. Let $n$ henceforth be their number. Then
$$
 n\le 3p+1 .
$$
For $n\ge2$ no contributor can be parallel to $v$ by (1). Projecting
perpendicular to $v$ and normalizing gives products at most
$2u_i\cdot u_j-1\le 1/p$. In fact the derivative of
$(t-xy)/\sqrt{(1-x^2)(1-y^2)}$ with respect to $x$ has the sign of
$tx-y<0$ when $t\le(1+1/p)/2$ and both $x,y>1/\sqrt2$. Take
$x=y=1/\sqrt2$ for the upper estimate. The polynomial
$$
 f(t)=(t-1/p)(t+b)^2,\qquad b=(1+1/p)/2
$$
has nonnegative coefficients in degrees one to three in the power
basis. The second-degree term has coefficient one. Thus its sum
over all pairs is at least $n^2(1-b^2)/p$, by the Gram matrices of
tensor powers and the trace bound on squared products in dimension
$p$. The same sum is at most $n f(1)$, proving the claim.

Set $C_{ii}=0$ and $C_{ij}=b_i b_j-2u_i\cdot u_j\ge0$ for $i\ne j$.
Every principal submatrix indexed by a set $I$ satisfies
$$
 \sum_{i,j\in I} C_{ij}\ge 2(1-1/p)(|I|-d)_+ .
 \tag{3}
$$
In fact let $P$ be the orthogonal projection onto the null space of
the Gram matrix on $I$. Twice that matrix equals
$b_I b_I^\top+\operatorname{diag}(1-a_i/p)_{i\in I}-C_I$.
Taking the trace after multiplying by $P$ gives
$\operatorname{tr}(PC_I)\ge(1-1/p)\operatorname{rank}P$.
Off the diagonal $|P_{ij}|\le1/2$, because twice a projection minus
the identity is orthogonal. Since the Gram matrix has rank at most
$d$, this proves (3).

## Thinning

Take a random set $I$ retaining each contributor independently with
probability $w_i$. Write $K=|I|$, $T=(K-d)_+$, $M=\sum w_i$,
$H=\sum w_i z_i^2$ and $U=\sum_{i\in I}a_i z_i^2$. By projection,
the decomposition above, and Cauchy,
$$
\begin{aligned}
 H^2&\le2\left|\sum_i w_i z_i u_i\right|^2\\
 &\le M\sum_i w_i b_i^2 z_i^2+
       \sum_i w_i^2 z_i^2(1-a_i/p)-\sum_{i,j}w_i w_j C_{ij}\\
 &= (M+1)H+\frac1p\sum_i w_i a_i z_i^2(M-w_i-p)
       -\mathbb E\sum_{i,j\in I} C_{ij}.
\end{aligned}
$$
Here $z_i z_j>1$ permits dropping these factors in the last sum.
The middle sum in the last line equals $\mathbb E[(K-d)U]$
before multiplying by $1/p$, by conditioning on each retained point.
If $M\le p$ it is nonpositive. Otherwise by (3) it suffices to show
$$
 \mathbb E[TU]\le 2(p-1)\mathbb E T .
 \tag{4}
$$
## Two conditional averages

Let $r=M/n$ and $A_I=\sum_{i\in I}a_i$. Then
$\mathbb E[A_I\mid K=k]\le(1-r)k$. Indeed conditional inclusion
probabilities are increasing in the original weights. The difference
between the joint probabilities of inclusion and size $k$ at indices
$i,j$ equals $(w_i-w_j)\Pr(|I\setminus\{i,j\}|=k-1)$.
Averaging the nonnegative products of the two differences proves
$\mathbb E[\sum_{i\in I}w_i\mid K=k]\ge kr$.

Also $\sum_{i\in I}z_i^2\le(1+1/p)k+1-1/p$ when $K=k$. The Gram
matrix of the vectors $\sqrt2 u_i$ on $I$ has diagonal two and other
entries at most $1+1/p$. Apply its quadratic form to the positive
vector of $z_i$ and project onto $v/\sqrt2$. Since $z_i^2>1$,
$$
 \mathbb E[U\mid K=k]\le (1+1/p-r) k +1-1/p .
$$

Finally
$$
 \mathbb E[KT]=M\mathbb E T+
 \mathbb E[\mathbf 1_{K>d} A_I]
 \le \big(M+(1-r)(d+1)\big)\mathbb E T .
$$
For the identity, the covariance of the $i$th inclusion indicator with
$T$ is $w_i(1-w_i)\Pr(|I\setminus\{i\}|\ge d)$ by independence.
This is $\mathbb E[\mathbf 1_{K>d}\mathbf 1_{i\in I}a_i]$.
For the inequality use the conditional bound on $A_I$ and
$K\mathbf 1_{K>d}\le(d+1)T$.

It follows that $\mathbb E[TU]\le F(r)\mathbb E T$, where
$$
 F(r)=(1+1/p-r)((3p+1)r+(1-r)(p+2))+1-1/p .
$$
The quadratic is concave, and at $r_0=p/(3p+1)<r$ its derivative is
$-(p^3+4p+1)/(p(3p+1))<0$. Moreover
$$
 2(p-1)-F(r_0)=
 \frac{8s^4+177s^3+1325s^2+3496s+1049}{p(3p+1)^2},
 \qquad s=p-7\ge0 .
$$
This proves (4), hence $H^2\le(M+1)H$. The desired bound $H-M\le1$
follows, including the empty case.
## Equality in a packing

Suppose $|v|=\sqrt2$. Equality requires a nonempty contributing set.
In the notation of the proof the possibilities for that set are
exactly as follows, with all pairs at mutual distance two.

* There are at most $d$ contributors and all are contacts.
* There are $d$ contributors, of which exactly one is stretched.
  This requires $h=4/p$.

In both cases $v$ must point along $\sum_i w_i u_i/b_i$. These
claims concern only the contributors.

Indeed if $M\le p$ every term in the middle sum with $a_i>0$ is
strictly negative. If $M>p$, the strict inequality $F(r)<2(p-1)$
forces $T=0$ almost surely, hence $n\le d$. Equality then requires
$(K-d)U=0$ almost surely. With any stretched point, an outcome
retaining that point and fewer than $d$ in total is impossible.
This gives the two lists. Also all $C_{ij}=0$, so the separation bound
is exact and any stretched leg must use the endpoint value of $h$.
Equality in Cauchy requires $z_i b_i$ constant and equality in projection
gives the claimed direction of $v$.

Conversely, in the two lists $C=0$, so for $y=\sum w_i u_i/b_i$
we get
$$
 2u_i\cdot y=\frac{M b_i^2+w_i(1-a_i/p)}{b_i}
            =\frac{M+1}{b_i}.
$$
Summing against $w_i/b_i$ and normalizing $y$ gives
$z_i^2=(M+1)/(b_i^2\sum_j w_j/b_j^2)$. Thus $H=M+1$.
All the $z_i$ exceed one since $M a_i<p$ in the second list
and every $a_i=0$ in the first. For the stretched leg the strict
inequality is $(p+1-a_i)a_i<p$, which holds for $0<a_i<1$.
