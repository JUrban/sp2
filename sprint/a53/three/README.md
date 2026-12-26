# Three frame classes in a rotating three-space

This settles both **$3+1+1$** and **$2+2+1$** in the extension of
[the line theorem](../../lead/line/README.md) to one rotating
three-space and ten common internal axes. Use the same normalization,
notation, and contradiction hypothesis of five layers of span below
$1/2$. Regard a frame as its three unoriented coordinate lines.
The estimates below use the following inputs for the cost on a pair
of distinct frames, in units of four times squared distance, with
parity corrected later on shared axes.

| Type | Geometry | Cost before shared axes |
|---|---|---:|
| H | one shared axis | $2/5$ |
| D | relative rotation of denominator three | $11/9$ |
| O | remaining pairs | $5/6$ |

In type H count the shared axis separately. The planar argument
proves H. The D and O estimates are the assumed three-space bounds.
Whenever all frames have a common axis the line theorem already
applies.

## Triangles of frames

On a D pair the change of frame multiplied by three is integral,
with columns signed permutations of $(1,2,2)$. Indeed integer
vectors of length three have either that form or a coordinate
equal to $\pm3$. A coordinate axis would leave a two-dimensional
integer block with column lengths three, forcing coordinate axes
throughout. In particular a type D matrix has no zero entries.

In a triple of distinct frames two type D pairs force the remaining
pair to be O. In the common frame write the other two matrices as
$M/3,N/3$. The columns of each numerator are proportional modulo
three. Indeed all residues are sign vectors and the dot product
of two such vectors vanishes modulo three only when they are
proportional. A residue line determines the frame, since up to
overall column sign the position of the coordinate of magnitude
one fixes all signs for this residue, and orthogonality requires
the three positions to be distinct. Thus the residue lines of
$M,N$ are distinct. Every entry of $M^\top N$ is nonzero modulo
three. The remaining matrix has denominator nine and no shared axis.

Two type H pairs also force the remaining pair to be O, unless
all three frames have one common axis. In the other case the two
shared axes at the common frame are orthogonal. They give a zero
entry in the remaining change of frame, excluding D. A common line
of the outer frames would have to be distinct from both these axes
and perpendicular to both. This would give each outer frame a
second shared axis with the middle one, impossible.

## Budget

For every pair let $b$ count its shared axes inside the three-space
and $c$ denote its listed cost. Take $(b,c)=(3,0)$ within a class.
Use the weight of the line theorem with the common *upper* cost
$11/9$. Write
$$
 a=3-11/9=16/9,\qquad w(t)=\frac{(a+4)t^2}{a+4t},
 \qquad \psi(t)=2(1-w(t)-w(1-t)).
$$
The sum $Q$ of squares on shared internal axes, with maximum
residue $m$, satisfies
$$
 Q>3-c+4m,\qquad 8\le c+Q+4(1-m)+v^2.
$$
Hence $w$ pays for parity as in the line theorem. There are
eleven common columns including height. Let $L=6-\sum_e w(t_e)$
on each. The two-class loss inequality gives $L\ge\psi(t_e)\ge0$
for every pair.

Put $g(n)=\lfloor n^2/4\rfloor$. The three-space contributes
at most $3\sum_i g(n_i)=6$ within the three frame classes of
sizes $n_i$. For type H use the shared column on the whole union
of those two classes, replacing its two individual estimates.
Thus on two classes of sizes $s,t$ the amounts to add to six are
$$
 B_H=\tfrac25st+g(s+t)-g(s)-g(t),\quad
 B_D=\tfrac{11}9st,\quad B_O=\tfrac56 st.
$$
Two H pairs use different shared axes, so these replacements can
be made together. Since the total demand is 80, it follows that
$\sum L\le\sum B-8$.

| Sizes | $B_H$ | $B_D$ | $B_O$ |
|---|---:|---:|---:|
| 3, 1 | $16/5$ | $11/3$ | $5/2$ |
| 1, 1 | $7/5$ | $11/9$ | $5/6$ |
| 2, 2 | $18/5$ | $44/9$ | $10/3$ |
| 2, 1 | $9/5$ | $22/9$ | $5/3$ |

Using the triangle exclusions above, the following are all cases
with nonnegative balance, up to switching equal classes. The type
order is $12,13,23$ in the displayed order of sizes.

| Sizes | Types | $\sum B-8$ |
|---|---|---:|
| $3,1,1$ | DDO | $1/6$ |
| $2,2,1$ | DHO | $16/45$ |
| $2,2,1$ | DDO | $1$ |
| $2,2,1$ | DOO | $2/9$ |
| $2,2,1$ | ODD | $2/9$ |

In particular for each pair the ten common internal coordinates
satisfy $\sum\psi(t)\le1$.

## Replacing the weight on the common columns

Use $f$ from [the five-point cut lemma](../../a17/cover13.md#rounding-a-column).
It is linear between successive tenths and its values times 100 are
$$
 0,1,4,9,16,25,36,49,69,91,100.
$$
In particular $f\ge t^2$. The value $.91$ at $.9$ means that
$f\le t$ need not hold. We use the cut lemma for the column
bound on $f$, without any pointwise upper bound by $t$.

First $m>.9$. Indeed
$$
 \psi(t)=\frac{4a(a+2)t(1-t)}{a(a+4)+16t(1-t)}.
$$
Both $\psi(t)/t^2$ and $\psi(t)$ are decreasing on $[.5,1]$,
and the former is decreasing throughout $(0,1]$ by differentiation.
We have $m>.5$ since $13m^2> a+4m$. Writing $Q_0$ for the ten
common squares, we obtain
$$
 1\ge\sum_{\rm common}\psi(t)\ge Q_0\psi(m)/m^2,
 \qquad Q_0>3-c+4m-bm^2.
$$
For $.5<m\le.9$ the lower bound
$((3-c)/m^2+4/m-b)\psi(m)$ decreases, and at $.9$ is at least
$(3+3.6-3(.9)^2)\psi(.9)/(.9)^2>1$ by the four possible
$(b,c)$. This proves the claim.

On $0\le t\le m$ we have
$$
 f(t)-t^2\ge(1-m)\big(t^2-\tfrac54\psi(t)\big).
$$
For $t\le.7$ the bracket is nonpositive by the monotone ratio.
On $[.7,.9]$ replace $1-m$ on the right by $.1$ when the bracket
is positive. The resulting difference of the two sides is concave
on each segment because $\psi$ is concave. It is positive at all
three knots, using $\psi(.7)>.41,\psi(.8)>.33,\psi(.9)>.20$.
For $.9\le t\le m$ use $f(t)\ge t$.

Retain $w$ on the $b$ shared axes in the rotating block. There
$w(t)-t^2\ge(1-m)4t^2/(a+4)$. Thus the gain over $Q$ is at least
$$
 (1-m)\left(Q-\tfrac54-\frac{a}{a+4}b\right)
 \ge4(1-m).
$$
Indeed $Q>3-c+3.6$ and each of the four possible $(b,c)$ gives
$3.6+3-c-5/4-ab/(a+4)>4$. This proves that $f$ on all eleven
common columns and $w$ on the other shared axes still pay every
demand. Consequently $\sum L_f\le\sum B-8\le1$, using
$L_f=6-\sum_e f(t_e)$ on a common column.

## Balanced cuts and parity

By [the cut check](../../a17/check_cover13.py), each common
column admits a cut of sizes two and three with indicators $d_e$
such that $f(t_e)\le d_e+L_f/2$ for all ten pairs. In particular
$L_f\ge0$ by summation. The integer check ran successfully with

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 15 venv/bin/python -B sprint/a17/check_cover13.py
```

Let $N_e$ sum the eleven cut indicators. Then $\sum_e N_e=66$
and every triangle has even perimeter in these counts. For any
pair its common cost is at most $N_e+1/2$. Each cross pair has
at most $7/5$ additional cost, and hence $N_e\ge7$. Each within
pair has at most three additional units, and hence $N_e\ge5$.

For $2+2+1$ these lower bounds sum to $8\cdot7+2\cdot5=66$.
Thus every count is odd, contradicting triangle parity.

For $3+1+1$ the seven cross counts sum to at least 49. On the
three pairs of the large class the rotating block has total cost
at most six, so their counts sum to at least $24-6-3/2=16.5$.
This sum is even and therefore at least 18, again exceeding 66.

## Related checks

The [independent audit](audit.md) covers the planar line theorem,
three-axis cost estimates, and the cases of four or five distinct
frames. The [individual-edge proof](pair.md) handles the remaining
exceptional $3+2$ split by a stronger simultaneous rounding estimate.
