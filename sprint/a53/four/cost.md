# The cost of a relative four-dimensional rotation

Consider an orthogonal matrix $Q$ with no common coordinate axis
between $I$ and $Q$. Set $H=\overline{\mathbb Z^4+Q\mathbb Z^4}$
and call $4\rho(H)^2$ its cost, where $\rho$ is covering radius.
This is the contribution of the block before parity correction in
[the independent block argument](../../lead/line/blocks.md).

**Theorem.** The cost is at most $4/3$, apart from two exceptions.

* If the least denominator of $Q$ is two, it is a Hadamard matrix
  divided by two. The cost is two.
* For a least denominator of five and
  $H=\mathbb Z^4+\mathbb Z(1,1,2,2)/5$ up to signed permutation,
  the cost is $36/25$.

The finite part is an integer and rational check of 448 candidate
matrices and ten small polytopes. Run at repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 15 venv/bin/python -B sprint/a53/four/cost.py
~~~

See [the checker](cost.py) and [the replay](cost.log).

## The dual lattice

Apply the [dual reduction in dimension three](../../lead/line/three.md#reducing-to-a-short-list)
to $M=\mathbb Z^4\cap Q\mathbb Z^4$, the dual of $H$.
It is a full lattice in the orthogonal complement of the linear
part of $H$. Successively choose shortest vectors in orthogonal
projections and lift them. If $a,b,c,h$ are their squared projected
lengths, each is at least $3/4$ of the preceding one. The cost is
bounded by $1/a+1/b+1/c+1/h$, ignoring absent terms. These facts
use only nearest integer reduction of one component at a time,
so work unchanged. The absence of shared axes gives $a\ge2$.
Ranks zero through two give cost at most $1/2+2/3<4/3$.

Three independent vectors force $Q$ rational. Indeed the integral
triples related by $Q$ have integral normal vectors of signed
three-row minors, carried to each other up to sign. This determines
$Q$ on a rational basis. Thus we can assume full rank. Write
$n=[H:\mathbb Z^4]=[\mathbb Z^4:M]$ by duality.

## The finite list

Assume cost greater than $4/3$. For $a\ge5$ even the sum
of four reciprocal bounds is at most
$(1+4/3+16/9+64/27)/5<4/3$, so $a\in\{2,3,4\}$.
Both types of squared length four, $2e_1$ and $(1,1,1,1)$ up
to signs and permutations, occur in the enumeration.

Let $u,v,w$ lift the first three shortest vectors. Write
$$
 G=\begin{pmatrix}a&d&e\\d&s&f\\e&f&t\end{pmatrix},
 \quad A=as-d^2,\quad B=at-e^2,\quad F=af-de,
 \quad C=\det G=(AB-F^2)/a
$$
for their Gram matrix and minors. Then $b=A/a$, $c=C/A$ and
$h=n^2/C$. Reducing the lift of $w$ first modulo $v$ and
then modulo $u$, and the lift of $v$ modulo $u$, permits
$2|F|\le A$, $0\le2d,2e\le a$ after sign choices.
Also $s,t\ge a$, $B\ge A$ by shortest-vector minimality.
The bounds
$$
 \frac1a+\frac{37}{9b}>\frac43,\qquad
 \frac1a+\frac1b+\frac7{3c}>\frac43
$$
follow from the successive $3/4$ inequalities. Thus
$b<74/15$ and $c<14$, whence
$s=b+d^2/a<6$ and $t=c+e^2/a+F^2/(aA)<17$.
The checker includes $s=6$ as well.

The routine `gram_triples` enumerates all integral triples in
these ranges up to signed coordinate permutations. It uses
nonnegative descending absolute coordinates for $u$, then
lexicographically descending coordinate pairs for $u,v$, with
first nonzero entry positive. This is possible by the remaining
signs and permutations fixing $u$. After appending $w$ it
canonicalizes the quadruple of rows. The list has 110 triples
in 69 Gram classes.

Both the triple in the $Q$ frame and its image in the standard
frame are on the list after independent signed permutations.
These transformations preserve both the cost and the exceptions.
For each two $4\times3$ column matrices $X,Y$ of the same Gram
matrix, with their signed normal vectors $p,q$, `rotation`
enumerates
$$
 Q=\frac{Y\operatorname{adj}(G)X^\top\pm qp^\top}{C}.
$$
The first summand maps $X$ onto $Y$ and vanishes on the normal.
The other term accounts for either possible orientation. The
checker also verifies orthogonality and the image of the triple.
This gives 448 tests before eliminating duplicates or irrelevant
cases.

For $Q=U/k$ reduced, `subgroup` enumerates $kH$ modulo $k$ by
adding the four columns of $U$ with independent coefficients
from $0$ to $k-1$. Its size is $n$. After treating denominator two
separately and removing shared axes, we check $h\ge3c/4$ and
$1/a+1/b+1/c+1/h>4/3$. Up to signed permutations this leaves
ten distinct groups.

## Bounding the ten cells

For any nonzero $v\in kH$, twice a nearest residual $x$ satisfies
$$
 |x\cdot v|\le |v|^2/k
$$
by comparison with the two translations $\pm v/k$.
The routine `slab_normals` chooses a small list of such strips,
favoring opposite shortest representatives modulo $2kH$.
No completeness of the list is needed. The checker verifies
membership and finds an independent quadruple, so the resulting
polytope is bounded and contains twice the whole Voronoi cell.

The routine `vertex_bound` takes each independent set of four
strip normals and all choices of signs for their equalities,
fixing the last sign by central symmetry. Signed minors solve
the four equations exactly and the checker verifies each solution
by substitution. It maximizes squared norm on the points satisfying
all strips. Every vertex of the bounded polytope occurs on this
list, so convexity gives an upper bound on the cost. The
[log](cost.log) lists all ten bounds. Only denominator five
exceeds $4/3$ and its order-five group contains $(1,1,2,2)$.

## Exceptional costs

In denominator two every row of $2Q$ has square four, and
a coordinate of magnitude two would force a shared axis. Thus
$2Q$ is Hadamard. The doubled grid sum is $2\mathbb Z^4+\mathbb Z\mathbf1$.
For coordinate residues $t_i\in[0,1]$ in the doubled torus the
two candidate costs are $\sum t_i^2$ and $\sum(1-t_i)^2$.
Their average is at most two and both equal two at $(1,1,0,0)$.

In the stated denominator-five case each coordinate cycles through
all five residues in steps of $2/5$ up to permutation. The average
squared distance in that coordinate is at most $9/25$ by convexity
between antipode breakpoints. At the doubled target
$(-1,5,1,-3)/5$ the five sums of squared distances are all
$36/25$. For example the group is realized by the orthogonal
matrix
$$
 \frac15\begin{pmatrix}
 4&1&2&-2\\1&4&-2&2\\2&-2&1&4\\-2&2&4&1
 \end{pmatrix}
$$
up to signed permutation.
