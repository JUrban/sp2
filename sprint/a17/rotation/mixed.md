# The complementary-lift estimate and the two-pair case

Work at separation $\sqrt2$, with ten or more common columns including stretched doubled heights as in the [parallel argument](../line14.md). In this note there are nine common internal axes and a four-dimensional block. Distinct axes frames in the block differ by $H/2$ with $H$ a sign matrix satisfying $H^TH=4I$. Shifts are arbitrary.

Suppose five layers fit in a span strictly below $1/2$. Let $D$ be the squared internal distance on a pair. Double and slightly stretch the heights to retain span below one. Then $4D+v^2\ge8$, strictly on pairs with unequal heights, so $4D>7$. Write $Q=\sum t_i^2$, $m=\max t_i$ for the square sum and maximum of the nine common internal circular distances $t_i$, measured on doubled phases modulo two.

## A quadratic parity penalty

On a pair in distinct frames the sum of doubled block grids is
$$
 2\mathbb Z^4+\mathbb Z(1,1,1,1).
$$
Indeed the columns of $H$ are odd in every position. In the first frame the two possible lifts modulo $2\mathbb Z^4$ have residuals $s_i$ and $1-s_i$ respectively. Each can be achieved by fixing a translation on the second block, then using the first frame's integer translations. The second site's parity may be preset by a common-axis shift. With the second site fixed we may round to the first checkerboard, paying at worst a parity flip on the largest residual among all thirteen axes.

**Lemma.** On such a mixed pair,
$$
 4D\le Q+2+4(1-m)^2. \tag{1}
$$
Put $h=1-m$ and arrange $s_1\ge s_2\ge s_3\ge s_4$. The two upper bounds beyond $Q$ are
$$
 \sum s_i^2+4\min(h,1-s_1),\qquad
 \sum (1-s_i)^2+4\min(h,s_4).
$$
For $0\le a\le b\le1$,
$$
 a^2+b^2-2(a+b)+4\min(h,a)\le2h^2.
$$
The left side is maximized at $b=a$ and then at $a=h$. Apply it to $(1-s_1,1-s_2)$ and $(s_4,s_3)$. Averaging the two lift bounds proves (1).

Consequently $Q>5-4(1-m)^2$, so $9m^2\ge Q$ implies $m>.7$. On a same-frame pair the simpler bound $4D\le Q+4$ follows by rounding with a parity flip in the block, since $4r^2+4(1-r)\le4$ for the largest block residual $r$.

## Scalar conversion

Use $w,\psi$ and the four rows $(C,f)$ of [the parallel argument](../line14.md). On a mixed pair,
$$
 \sum (w(t_i)-t_i^2)\ \ge\ 4(1-m)Q/(3+4m)\ \ge\ 4(1-m)^2.
$$
The second step follows from $5-4(1-m)^2\ge(3+4m)(1-m)$ when $m\ge2/7$. Thus the block can be charged two and the common axes $w$.

Whenever $\sum\psi(t_i)\le C$, the same conclusion holds with $f$ in place of $w$. For $m\ge.95$ this uses $f(m)=m$ and $m(1-m)\ge4(1-m)^2$. Otherwise, for each slab $[a,b]$ of width $.001$ from $.7$ to $.95$, put $G=4(1-a)^2$, $R=5-G$. Since $\psi(t)/t^2$ decreases, $R\psi(b)>Cb^2$ excludes the slab. On the other slabs choose $\alpha\ge G/R$, $\beta=(\alpha R-G)/C$ with
$$
 f(t)-t^2\ge\alpha t^2-\beta\psi(t),\qquad 0\le t\le b .
$$
The [rational check](check_mixed.py) intersects the linear inequalities in $\alpha$ at knots through $b$ and at $b$. Concavity between knots gives the whole interval. Summing and using $Q>R$ pays $G$, as claimed.

## Application to a split into two pairs and one singleton

Suppose the five frames in the block have classes of sizes $2,2,1$. Give the first pair block words $0000,1111$, the second pair $0011,1100$, and the singleton $0101$. Their Hamming distances give exactly four units on same-frame edges and two on mixed edges. Each word column is a balanced cut.

By the preceding estimates with $w$, the ten common columns have total loss at most $60+24-80=4$. Thus the [parallel rounding proof](../line14.md) applies on these ten columns, with the four word columns fixed. In detail the common-column loss is at least $\psi(t)$ for each distance in the column, so the first row is valid for each mixed comparison. Whenever a common column fails the simultaneous rounding inequalities, its surplus reduces the available $C$ as in the parallel proof. The mixed scalar conversion is valid in every row, and within-group comparisons use $Q+4$ throughout. Finally all fourteen columns are balanced cuts and the same count lemma gives a contradiction, including when all positively weighted height differences vanish.

This rules out a five-layer window of span below $1/2$ with the indicated split. The same argument applies when each frame class has size at most two and any two distinct frames have the stated relative form. Assign the actual pairs to different antipodal word pairs and let the other layers fill unused words. $\square$
