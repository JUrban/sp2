# Transfer unused diagonal weight to pairs closer than sixty degrees

[Total weight criterion](../total/tapers.pdf) · [Weighted cap of 576](../chain/boost.md) · [Larger widths for directional prices](longer.md)

Use a weight $w_i=f(x_i)$ at squared leg length $4+x_i$ in a
packing star, where $f$ is convex, continuous and nonincreasing on
$[0,h]$, one at zero and zero at $h$. Extend it by zero to larger
arguments, with $0<h<4$. Use the positive weights only. Write
$a_i=1-w_i$ and $t_{ij}$ for the angular products. They satisfy
$t_{ij}\le c=1-2/(4+h)$ for $i\ne j$.

## Best possible diagonal estimate using just one pair

The largest possible $(w_i+w_j)/2$ at product $t\le c$ is $1-\beta(t)$,
where
$$
 \beta(t)=
 \begin{cases}
 0,&t\le1/2,\\
 (1-f(16t^2-4))/2,&1/2<t\le\sqrt{4+h}/4,\\
 1-f((t\sqrt{4+h}+\sqrt{t^2(4+h)-h})^2-4)/2,
  &\sqrt{4+h}/4<t\le c .
 \end{cases}                                           \tag{1}
$$
In this statement allow zero weights at $h$. If $f$ vanishes earlier,
the bound still holds for positive weights.

In fact for fixed $s=x_i+x_j$, the upper bound
$(4+s)/(2\sqrt{(4+x_i)(4+x_j)})$ and the sum of the weights
are both maximized by taking the smallest possible $x_i$, namely
$\max(0,s-h)$. The angular bound then increases strictly with $s$,
and the sum of weights decreases weakly. For $t>1/2$ use the least
$s$ giving that product. For $s\le h$ take $x_i=0$ and solve for
$x_j=16t^2-4$. In the other case take $x_j=h$ and solve
$r^2+h=2t r\sqrt{4+h}$ for $r=\sqrt{4+x_i}$. The root at least two
is the one with the plus sign since $h<4$. The extreme pair at
separation two realizes this bound for $t>1/2$. For lesser products
take two contacts.

## Additional saving from the rest of the star

Take a proposed bound $N\ge4$, $m=N-1$, and $0<U<m$. Assume
$$
 \sum_{j\ne i,\ t_{ij}>1/2} w_j\le U .                \tag{2}
$$
For the linear taper through width $1/3$ we can take $U=576$ by
the linked projected bound. Use the positive kernels $B,W$ and
admissible pair $K,J$ of Proposition 4 in the total weight paper,
with $D(t)=W(1;t,t)$. Equivalently, $B$ gives a positive semidefinite
zonal kernel on the sphere and $W(t_{jk};t_{ij},t_{ik})$ a positive
semidefinite kernel on $j,k\ne i$ for each root $i$. Use $K\ge0$ and
$\sum_{k\ne i,j} w_k J(t_{ij};t_{ik},t_{jk})\le K(t_{ij})$.
Choose $d_0\ge0$ such that
$$
 D(t)\ge d_0\qquad(-1\le t\le1/2).
$$
Define
$$
 L(t)=(1-\beta(t))D(t)+B(1)-
  \frac{N-2}{N U}\big[B(1)N+d_0(m-U)\big]\beta(t).
$$
If the following strict inequality holds at every feasible triple
of angular products, then the total weight is strictly below $N$.
$$
 \sum_{\mathrm{cyc}}
 \left[\frac{N-2}m W(t;u,v)+B(t)+\frac{L(t)}m
          +K(t)-(N-2)J(t;u,v)\right]<0.              \tag{3}
$$
Feasibility here means $-1\le t,u,v\le c$ and
$1+2tuv-t^2-u^2-v^2\ge0$.

### Proof

As in the total weight paper, dilate about the center to achieve
mass $N$ if necessary. This works by continuity and finiteness inside
the cutoff. Both (2) and the price bound are assumed to apply to
the new star. Sum (3) over distinct ordered triples with product
weights. Omit the common factor three and multiply by $m$. Let
$\delta_{ij}=(w_i+w_j)/2$, $A=\sum_i w_i a_i$.

* The terms with $K,J$ have nonnegative sum since $N-2\delta_{ij}\ge N-2$.
* The terms with $W$ and $(1-\beta)D$ have sum at least
$$
 (N-2)\sum_{i\ne j} w_i w_j(1-\delta_{ij}-\beta(t_{ij}))D(t_{ij}).
$$
  Indeed positivity loses only the missing diagonals with coefficient
  $\delta_{ij}$ after exchanging endpoints. Every summand is
  nonnegative by (1). On $t_{ij}\le1/2$ we may keep at least
  $d_0(1-\delta_{ij})$ in place of the last two factors.
  After symmetrizing the sum over that domain this gives at least
  $(N-2)d_0(m-U)A$ by (2).
* As in the total weight argument, the terms with $B$ and $B(1)$
  together contribute at least $B(1)N(N-2)A$. In detail put
  $Y=\sum_i w_i y_i$, $Z=\sum_i w_i a_i y_i$ using Gram vectors for
  $B$. Before multiplying by $m$ the off-diagonal kernel sum is
$$
 (N-2)|Y|^2+2Y\cdot Z
  -B(1)\big[(N-2)(N-A)+2\sum_i w_i^2 a_i\big].
$$
  The first two terms are at least $-B(1)A^2/(N-2)$.
  Use $\sum w_i^2 a_i\le A-A^2/N$ and the lower bound
  $B(1)[(N-2)(N^2-N+A)+2mA]/m$ for the constant term,
  since $\sum_{i\ne j}w_iw_j(a_i+a_j)\ge2mA$.
  The remaining quadratic in $A$ has coefficient proportional to
  $2/N-1/(N-2)\ge0$.

Finally
$$
 \sum_{i\ne j} w_iw_j\beta(t_{ij})
 \le\sum_i w_i a_i\sum_{j\ne i,\ t_{ij}>1/2}w_j\le UA .
$$
Each ordered pair has remaining mass $N-2\delta_{ij}\le N$.
Hence the negative correction in $L$ costs at most the two retained
amounts, a contradiction.

### Variant

If (2) holds with its summands increased by factors
$p(t_{ij})\ge1$, the $\beta$ multiplying the **square bracket**
in $L$ can be replaced by $p\beta$. Only the last estimate changes.
For the unmodified statement we need no radius dependence in the
angular witnesses and only one additional sign test, on $D$ over
a single interval.
