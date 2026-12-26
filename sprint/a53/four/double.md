# Two variable blocks with a mixed four-space

Use [the incidence and parity reduction](mixed.md) and its notation.
Let $F$ denote the mixed four-space with sizes $(2,2,1)$, types
HDO in the order $AB,AC,BC$, where $C$ denotes the singleton.
The block contributes at most $20+19/9$. Let $T$ denote an
exceptional three-space of split $(3,2)$, contributing at most
$9+6(11/9)$. The cases to exclude here are $F+F$ and $F+T$.
No compatibility of their partitions is required.

## Common costs

For one pair of layers write $j$ for the number of H comparisons
and $c$ for the total block costs ignoring shared axes. Let $I$
be the internal axes shared among all five layers outside these
two blocks, $J$ the axes shared by this pair within the blocks.
On $I\cup J$ write $Q=\sum t^2$ and $m=\max t$.
Then
$$
 7<4D\le c+Q+v(1-m),\qquad v=4-2j,\qquad
 Q>r+vm,\quad r=7-c-v .
$$
This is the H parity saving from [the reduction](mixed.md).
The following table gives parameters $a$ and available total loss
$C_0$ including the height column.

| Blocks | $|I|$ | $a$ | $C_0$ |
|---|---:|---:|---:|
| $F+F$ | 5 | $1/3$ | $2/9$ |
| $F+T$ | 6 | $4/9$ | $4/9$ |

In both cases $r\ge a$. Use $w(t)=(a+4)t^2/(a+4t)$
and $p(t)=2(1-w(t)-w(1-t))$. This $w$ pays for parity, since
$4Q/(a+4m)\ge v$. Use the [circle loss bounds](README.md#converting-and-rounding-the-ten-common-columns)
on every axis, giving
$$
 C_0\ge\sum_I p(t)+\tfrac12\sum_J p(t)
 \ge (Q-|J|m^2/2)p(m)/m^2 .
$$
It follows that $m>.9$. Indeed $Q\le(|I|+|J|)m^2$ excludes
$m\le.5$ by the endpoint comparison with the positive line
$r+vm$, and $((r+vm)/m^2-|J|/2)p(m)$ is decreasing on
$[.5,.9]$ with terminal value exceeding $C_0$.
[double.py](double.py) checks all combinations using exact fractions.

Use $f$ linear between tenths with values times 100 given by
$$
 0,1,4,9,16,26,39,54,70,90,100.
$$
Write $\alpha=(1-m)/m\le1/9$. For $0\le t\le m$ we have
$$
 f(t)-t^2\ge\alpha\big(t^2-(a/C_0)p(t)\big).
$$
Through $.9$ the checker tests each knot with $\alpha=0,1/9$.
Use concavity between knots. Above $.9$ use $f(t)=t$.
Thus using $f$ on $I$ and $t$ on $J$ gives an excess at least
$\alpha(Q-a)\ge v(1-m)$, enough for the demands.

## Rounding in the small-loss range

On each common column including height let $q_e=f(t_e)$,
$L=6-\sum_e q_e$. For any distinguished pair we have
$$
 L\ge1.7\min(t,1-t).
$$
This is checked at all 10,626 sorted phase vertices on the mesh
of tenths fixing one phase at zero. Since both terms are affine on
each ordered simplex and $.5$ is a knot, the bound holds throughout.
The exact check can be replayed with

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 15 venv/bin/python -B sprint/a53/four/double.py
~~~

As $\sum L\le C_0\le4/9$, each circular distance is below $.3$
or above $.7$. Nearness is transitive, and three mutually far
phases cannot occur by the perimeter bound two. The far pairs
form a cut. This cut is balanced since otherwise its column cost
is at most $4+6(.09)$, impossible. Write $N_e$ for the total
number of cuts separating the pair and $R_e$ for the positive part
of $\sum q_e-N_e$. In each column uncut terms are at most
$.3t\le3L/17$ by the formula for $f$. Cut terms are at most one.
Hence
$$
 R_e\le3C_0/17,\qquad \sum_eR_e\le12C_0/17.
$$

## Counts and deficits

Write each pair's maximum block contribution (including one
per shared axis) as $B_e+u_e$, summing the following entries
over both blocks. Here the letters $A,B,C$ in the edge column
refer to the frame classes within a particular $F$.

| Block | Edge | Integer part | Extra |
|---|---|---:|---:|
| $F$ | $AA,BB$ | 4 | 0 |
| $F$ | $AB$ | 2 | 0 |
| $F$ | $AC$ | 2 | $2/9$ |
| $F$ | $BC$ | 1 | $1/3$ |
| $T$ | same frame | 3 | 0 |
| $T$ | different frames | 1 | $2/9$ |

Put $d_e=\sum_J(1-t)$. The demand gives
$$
 0\le d_e\le E_e+u_e+R_e,\qquad E_e=N_e+B_e-8 .
$$
Since $u_e\le2/3$ we have $u_e+R_e<1$ and the integer $E_e$
is nonnegative. Each $F$ contributes 22 to the sum of integer
parts, each $T$ contributes 18. Thus $\sum E_e=0$ for $F+F$
and $\sum E_e=2$ for $F+T$. On each $F$ the triple $A,A,C$
shares an axis, so the sum of the three deficits on that axis
is at least one. On $T$ the triple of equal frames contributes
at least three deficits by the same perimeter argument.

For **$F+T$** take the union of the two indicated triangles.
The total of $d_e$ there is at least four. The $F$ extra units
sum to at most $10/9$ even over all edges. The $T$ extras
on the union sum to at most $4/9$, since only edges of the
other triangle can cross its partition. This gives
$$
 4\le 2+10/9+4/9+(12/17)(4/9)<4,
$$
a contradiction.

For **$F+F$**, $E_e=0$ throughout. Odd counts $N_e$ therefore
form the symmetric difference of the two sets of $BC$ edges.
Each is a two-edge star with center the singleton. The odd
counts must form a cut by the parity of the words of the five
vertices. Since this cut has at most four edges, it is either
empty or a four-edge star.

* If empty the two stars coincide, so both $A,A,C$ triangles
  coincide. On this triangle the extras are at most $8/9$ in
  total, giving $2\le8/9+(12/17)(2/9)<2$.
* Otherwise the stars are disjoint as edge sets, with the same
  center and complementary leaves. The second block interchanges
  $A$ and $B$ of the first. The two $AA$ vertices and the two
  $BB$ vertices each have identical words within the pair since
  $N_e=0$ on both edges. Every balanced cut must then separate
  these two classes, giving six separations between any $A$ and
  any $B$. But $N_e=8-2-2=4$ on these comparisons.

This excludes both block combinations.
