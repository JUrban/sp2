# Projected Leech packings in 20D and 22D

**Result.** Each of the following models satisfies both
[Theorem 1](README.md) and [Theorem 2](local.md), including periodic
strictness up to isometry. The density ceiling is sharp under the
respective local hypothesis. No unrestricted optimum is asserted.

| Dimension | Model | Center density |
|---|---|---|
| 20 | Four translates of a Leech section | $\tfrac12(7/8)^{10}$ |
| 22 | Three translates of a Leech section | $\tfrac{3}{\sqrt{12}}(11/12)^{11}$ |
| 23 | Leech section | $1/2$ |
| 24 | Leech lattice | $1$ |

The projected models use the Conway–Sloane antipode construction.
For the 22D model the supplied
[three-translate check](../../external/alexlegeartis_SpherePackings/research/leech22_anticode_20261126/LOCAL_RIGIDITY.md)
already treated the original cell. The new part here is a way to
rule out every nonidentity complex character by eliminating the phases
using pairs of contact vectors. It supplies both uniformity over
supercells and the local density theorem with vacancies.

Run `python sprint/a10/leech.py` with NumPy, SymPy and python-flint.
See [replay](leech.log). All matrix computations used in the proof
are over integers or a prime field.

## 1. Models, periods and contact sets

Use raw coordinates in $\mathbb Z^{24}$ divided by $\sqrt8$.
Generate the binary Golay code by the shifts $0,\ldots,11$ of the
mask $0{\rm xae3}$ and append the parity bit. The check confirms the
weight distribution, the all-ones word, and surjectivity of the first
$m$ bits for $1\le m\le4$. Use the Leech lattice of vectors of common
parity $b$ with $(x-b{\bf1})/2$ modulo two in this code and
$\sum x_i\equiv4b\bmod8$. This is a subgroup because the all-ones
word belongs to the code. Its raw minimum square is 32. For even
vectors this follows from minimum code weight eight or the sum condition
in the zero word. For odd vectors the all-unit representative has
sum divisible by eight, so one coordinate must have magnitude at least
three. The full shell of square 32 consists of the following vectors.

* Two entries $\pm4$ and the others zero.
* Entries $\pm2$ on an octad with an even number of minus signs.
* A sign vector from a codeword, with one entry multiplied by $-3$.

For dimensions 22–24 set $m=25-n$ and project orthogonally to the
subspace where the first $m$ entries agree. Use coordinates
$(\sum_{k\le m}x_k,x_{m+1},\ldots,x_{24})$. The physical metric is
$D/(8m)$ with $D=\operatorname{diag}(1,m,\dots,m)$. Periods are the
Leech vectors already in the subspace. The index of this period
lattice in the integer coordinates is
$$
 d=m\,4^n/2^{13-m}.
$$
Indeed the common first value is represented by its $m$-fold multiple.
In the $n$ coordinates using that common value itself, there are
$2\cdot 2^{13-m}$ residues modulo four before imposing the extra
factor two for the sum constraint. This gives covolume
$d/(8^{n/2}\sqrt m)$, respectively $\sqrt{12},2,1$.

For 23D and 24D take just these periods. In 22D take the projections
of all Leech vectors whose first triple is congruent modulo the real
diagonal line to one of
$$
 (0,0,0),\quad (2,0,0),\quad (0,-2,0).
$$
Each nonempty label gives one translate of the periods by subtraction.
Each oriented difference up to sign is the class of $2e_i$ in three
coordinates. Its perpendicular projection has physical squared length
$1/3$. Thus the minimum squared distance is at least $4-1/3=11/3$,
and the shell vectors in the three classes supply contacts (and verify
nonemptiness).

For 20D keep the last twenty raw coordinates and use the exact first
four entries as labels
$$
 0000,\quad2000,\quad1111,\quad(1,1,1,-1).
$$
Each pair differs by raw squared length four, so the minimum squared
distance after projection is at least $4-4/8=7/2$. Again the shell
verifies nonemptiness and attainment. The period lattice has first
four entries zero, so it has only even vectors. There are $2^8$
admissible residues modulo four before the sum constraint, giving
index $d=2\cdot4^{20}/2^8=2^{33}$, or physical covolume eight. Set
$m=1$ and $D=I$ in the metric formula for this case.

In each dimension consider the contact set $S$ obtained by projecting
shell points with a specified label difference. The check verifies
centering and a positive scalar second moment in Euclidean coordinates
for every required edge of the motif. The numbers are 5120 contacts
per edge in 20D, 20736 in 22D and respectively 93150 and 196560 full
shell vectors in the two lattice cases. On the first edge, or whole
shell for a lattice, the linear and quadratic monomials together have
full column rank by reduction modulo 101. Thus summing the rows gives
positive stress proportional to trace. Equality in all the contact
rows forces the symmetric metric change and the first relative shift
to vanish, then all shifts agree by spanning on the remaining edges.
This proves property 1. Opposite orientations in a lattice shell simply
combine their weights.

## 2. The lattice cases

For $n=23,24$ the check takes 40 shell periods $p$ which generate the
period lattice by an integer Hermite normal form determinant test.
For each such $p$ the shell vectors $q$ with $p-q$ also on the shell
span the space, certified modulo 101. If a character coefficient $u$
is nonzero, pick such a $q$ not perpendicular to it. Then $\chi(q)=1$.
If $p\cdot u\ne0$, $\chi(p)=1$ directly. Otherwise $(p-q)\cdot u\ne0$,
again giving $\chi(p)=1$. This proves property 2.

## 3. Eliminating character phases

For 20D and 22D use just the first motif edge and write $u,v$ for the
two unknown displacement covectors, with the physical change of metric
absorbed in them. If either is zero then both are zero by spanning, and
so are all other sites. Otherwise the quadratic form
$$
 F(x)=(x\cdot u)(x\cdot v)
$$
is nonzero over $\mathbb C$. For $s\in S$, let $t_s$ be its period offset
on this edge. The equations are
$s\cdot u=\chi(t_s)s\cdot v$.

Let $p$ be any minimum period with $\chi(p)\ne1$. Pair $s$ with $s+p$
whenever $s^TDp=-16m$. Both belong to $S$, since adding this period
keeps the normal label and preserves squared length. Put $X=2s+p$ and
$\rho=\chi(p)$. Eliminating the first phase gives
$$
 ((X+p)\cdot u)((X-p)\cdot v)
   =\rho\,((X-p)\cdot u)((X+p)\cdot v).
$$
It follows that $F(X)-F(p)$ is a linear function of $X$ on this list
of pairs. Its linear coefficients may be different for every $p$.
This necessary condition is **linear** in the common quadratic form.

For any $p$ used, $X$ is perpendicular to $Dp$ in raw coordinates.
We require the matrix of $X$ rows to have rank $n-1$ modulo 101, hence
also over the rationals. Adjoin the quadratic columns
$X_iX_j-p_i p_j$ for $i\le j$ and reduce the rows over the same field.
The remaining rows after eliminating the linear columns are necessary
constraints on the quadratic coefficients over that field. In a stack
of such tests with separate linear variables, if the reduced common
kernel has dimension $k$ modulo 101 then the space of admissible
quadratic forms over $\mathbb C$ has dimension at most $k$. Indeed
the rank of the full integer system is at least its modular rank, and
the rank of the separate linear columns is the same in both fields.

The check selects shell periods $p$ generating the whole lattice
(determinant $d$ again). If $\chi$ is nontrivial, some such $p$ has
$\chi(p)\ne1$. Start with its constraints. For each further period $q$
with $q+p$ also a minimum period, **at least one** of $q,q+p$ has
character value different from one. Branch into these two cases,
adjoining the corresponding constraints. This procedure never loses
a possible solution. No claim of independent character values is
needed. The modular kernel on each branch is updated by multiplying a
basis matrix by the kernel on the newly restricted coordinates. The
entries are at most 100 in absolute value, with at most 350 factors in
each scalar product, well within signed 32-bit arithmetic.

In 22D every branch terminates at dimension zero. In 20D use only
periods having all entries in $\{0,\pm2\}$. Every $s\in S$ has the
same alphabet. When $p_i\ne0$, the coordinate $s_i$ or $s_i+p_i$
vanishes, so $X_i^2=p_i^2$. Thus the form $x_i^2$ satisfies each
test whose period has nonzero $i$th component. The checker may
therefore also terminate at dimension one if there is one coordinate
common to all selected period supports. In that case the *complex*
kernel is precisely spanned by $x_i^2$. Both $u,v$ must be multiples
of that coordinate covector by unique factorization.

## 4. Excluding the coordinate case in 20D

All $s$ of the first edge with $s_i\ne0$ must now have equal phase.
Their differences generate at least $4D_{20}$. Indeed each seven-coordinate
support has all signs with one prescribed parity. Flipping two of them
gives every signed root on those two axes scaled by four, since the
starting two signs are arbitrary. Every other axis shares a support
with $i$, as the checker verifies. Roots using $i$ generate $D_{20}$.
It follows that $\chi$ is trivial on $4D_{20}$.

Use the edge from $0000$ to $1111$. For every Golay word with the
first four bits zero, let $a$ be its remaining sign vector. All twenty
vectors $a-4a_j e_j$ occur in this edge and have equal phase within
that word. They span since $20\ne4$. Thus the two endpoint covectors
agree up to that phase. Since the first is nonzero, the phase is the
same across all words. The differences between these lists represent
all classes of the period lattice modulo $4D_{20}$ by the residue
description in §1. Hence $\chi$ is trivial on the whole period lattice,
a contradiction. This finishes property 2 and the proof.

