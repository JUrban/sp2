# Common neighbors and 2160 lines in 16 dimensions

**[Counting contacts through common neighborhoods](chords.pdf)** · [Source](chords.tex) · [Three prices](star/README.md) · [Midpoint reflections](gap/README.md)

Research draft, 30 December 2026. All angles below are scaled as
$x_{ij}=4\langle u_i,u_j\rangle$ for a choice of one **unit** vector on
each of a finite set of distinct unoriented lines. Suppose

$$ |x_{ij}|\in[0,1]\cup\{2\}\qquad(i\ne j). $$

Call $i,j$ adjacent if $|x_{ij}|=2$ and exceptional if $0<|x_{ij}|<1$.
For an exceptional pair, let $m^+_{ij},m^-_{ij}$ count the common
adjacent lines $k$ with $x_{ij}x_{jk}x_{ki}$ positive and negative,
respectively. Both counts are independent of all choices of signs.

**Theorem.** There are at most 2160 lines if, summing over exceptional pairs,

$$ \sum |x_{ij}|\left(m^+_{ij}-\tfrac25m^-_{ij}\right)
   \ \le\ 4\sum x_{ij}^2. \tag{1} $$

Equality in the cardinality bound forces no exceptional pairs. The
4320 unit vectors obtained by taking both orientations are then a
spherical 7-design. The minimal lines of Barnes–Wall attain the bound.

For example, the simple rule $m^+_{ij}=0$ suffices. So does
$m^+_{ij}\le 4|x_{ij}|+\tfrac25m^-_{ij}$ separately for each exceptional
pair. In the first example, orienting any two neighbors of a line to
have product $1/2$ with its chosen representative, their mutual product
cannot be in $(0,1/4)$. Other real products in the indicated intervals
are allowed.

**Application to stars.** Take centers at distance two from a common
center in a packing of unit balls. Suppose their pairwise squared
distances are in $\{4\}\cup[6,10]\cup\{12,16\}$ and that (1) holds for
the lines they determine, counting each line just once. Then there are
at most 4320 such centers. At equality the star is antipodal, a scaled
spherical 7-design, and all its products are integers. Indeed, divide
the vectors by two and identify opposite signs. The squared chord for
the original endpoints is $8-2x_{ij}$.

**Application to density.** Suppose a packing has all squared distances
in $\{4\}\cup[6,10]\cup[12,14]\cup[16,18]\cup\cdots$. At each center
with more than 4320 contacts assume additionally that its contact star
has no squared chord in $(12,14]$ and satisfies (1). Such a star cannot
occur, by the preceding application. Thus the reversed kernel at
$c=H(8)$ in the [contact proof](../../../defect/interpolate/full/even/quad/reverse/reverse.pdf)
has neighbor sum at most 4320 at every center. Its positive Fourier
transform gives center density at most $1/16$, including for nonperiodic
packings by the same window argument. The extra conditions concern
only contact stars. The theorem leaves the general kissing and packing
problems open.

## A three-point inequality

Write $P_k^d$ for the zonal polynomial on the unit sphere in $\mathbb R^d$,
normalized by $P_k^d(1)=1$. For a triple of distinct lines take
$x=x_{ij}, y=x_{jk}, z=x_{ki}$. Write
$q=(1-y^2/16)(1-z^2/16)$ and define

$$ Z_k(x;y,z)=q^{k/2}P_k^{15}\left((x/4-yz/16)/\sqrt q\right). $$

Fixing the line $k$ as pole gives a positive semidefinite matrix on
the remaining lines, by projecting their representatives to its
orthogonal complement and including the two norm factors. We use the
same formula for the diagonal, with $x=4$, $z=y$.

For a real argument $t$ set $C=1_{|t|=2}$, $A=1-C$, $H=1_{0<|t|<1}$.
Take the following column vectors (listed as rows).

$$
\begin{aligned}
U_0(t)&=(C-280/2159,\ At^2-1024/2159,\ Ht^2),\\
U_1(t)=U_3(t)&=(At,\ Ct,\ Ht,\ Ht(1-2t^2)),\\
U_2(t)&=(A,\ At^2,\ C,\ Ht^2),\\
U_4(t)&=(1,\ t^2/4,\ Ht^2).
\end{aligned}
$$

The 45 scalar entries of `lines.json` give three positive
$b_2,b_4,b_6$ then the upper triangles in row order of five positive
definite matrices $F_0,\ldots,F_4$ of sizes $3,4,4,4,3$. Set

$$
\begin{aligned}
B(x)&=3b_2P_2^{16}(x/4)+8b_4P_4^{16}(x/4)+16b_6P_6^{16}(x/4),\\
K(x;y,z)&=\sum_{k=0}^4(1+3k^2) Z_k(x;y,z) U_k(y)^t F_k U_k(z),\\
D(y)&=K(4;y,y),\\
S(x,y,z)&=\tfrac13\sum_{\rm cyc}\left(
   K(x;y,z)+D(y)/2158+B(x)+B(4)/2159\right).
\end{aligned}
$$

Summed over ordered distinct triples from **2160** lines, $S$ gives a
nonnegative result. The $D$ terms restore the diagonal of each projected
matrix with each pole fixed. The $B(4)$ terms restore the diagonal of the
ordinary zonal sum, which has multiplicity 2158. The kernels with the
$F_k$ factors remain positive semidefinite by the Schur product theorem.

Let $I(x;y,z)$ be zero unless $|y|=|z|=2$, in which case take it
to be $1$ for positive $xyz$ and $-2/5$ for negative $xyz$. In the
next expression we only need $I$ for exceptional $x$. With
$\delta=9/20000$ the rational certificate proves

$$ S(x,y,z)+\delta\sum_{x\ {\rm exceptional}}x^2
  \ \le\ \frac{2158\delta}{4}
        \sum_{x\ {\rm exceptional}} |x| I(x;y,z). \tag{2} $$

Here the sums run over the three cyclic placements. The inequality is
strict as soon as one argument is exceptional, with equality otherwise.

Sum (2) over ordered distinct triples. Each ordered exceptional pair
occurs three times in each placement of its third index, giving
$3\cdot2158\delta\sum x_{ij}^2$ on the left in addition to the nonnegative
sum of $S$. The right side counts exactly the common neighbors with their
signs. Condition (1) now precludes any exceptional pair.

If the set has size $n>2160$, take the expectation over uniform subsets
of size 2160. After dividing out the sampling probability of one pair,
the right side of (1) in this comparison stays unchanged, and the left
side is multiplied by $2158/(n-2)$. This preserves the inequality since
its right side is nonnegative, even if the left side is negative.
Strictness would hold in expectation if any exceptional pair existed.
Thus every subset of size 2160 has no exceptional pairs.

Each such subset gives equality for the sum of $S$, so all three even
zonal sums vanish separately. Its antipodal double integrates harmonics
of degrees 2, 4 and 6 exactly, and all odd degrees by symmetry. For
$n>2160$, swapping one line would leave this true for degree 2, forcing
the old and new rank-one orthogonal projections to agree. This
contradicts distinctness and proves the theorem.
## Replay

Run the following from this directory. The first path uses Python with
python-flint and NumPy. The second uses only the Python standard library.

```bash
set -eo pipefail
python -IB check.py lines.json | diff -u check.log -
python -ISB lines.py lines.json | diff -u lines.log -
```

The common input has SHA-256
`24ba50db76f26fe437795ab67194e3c0d915c16d23ff9cf902258f5a8ad74c97`.
The two paths check positive definiteness by leading minors and Schur
complements respectively.

The cyclic test is symmetric, and flipping any two signs does not
change it, by the parity of $U_k$ and of the zonal polynomial. For
magnitudes in $\{0,1,2\}$ there are 14 cases including the signs of the
nonzero products. Both programs check all 14 identities exactly. No
Gram determinant restriction is needed.

For the other 16 cases, first sort the fixed magnitudes in $\{0,1,2\}$,
then use $r,ru,rv$ as needed for the exceptional magnitudes with the
largest first, $0<r<1$, $0\le u,v\le1$. Put the sign, when needed, on
the last exceptional argument. Keep the exceptional flag on the
polynomial even at the boundary of this closed parameter cube.

The left minus right side of (2) has degree at most 12 in each variable.
Indeed, a projected term has total degree at most $2k$ before multiplying
by the two columns, each of degree at most $2,3,2,3,2$ respectively.
The same bound works on the diagonal. The substitution preserves the
bound in each variable separately. In the case of two fixed 2s the
polynomial is divisible by $r$. In every other case it is divisible
by $r^2$.

The first program expands by the Gegenbauer recurrence, checks the
division and proves strict negativity of the quotient by its tensor
Bernstein coefficients after subdivision. The second evaluates the
scalar formula with explicit zonal powers on the 13-point grid in each
variable. Exact interpolation recovers the degree-12 Bernstein ordinates.
In boxes meeting $r=0$ the first one or two layers have to vanish, as
appropriate. Every other ordinate has to be strictly negative. Positive
Bernstein weights away from the zero face then give (2). Both covers
use at most five terminal boxes per case.
