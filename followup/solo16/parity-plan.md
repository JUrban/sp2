# Next lattice experiments after the first pair bound

Use the minimum-one normalization of [residue.md](residue.md), with $N=65535$. A line means a pair $\{\pm v\}$ even if vectors of different lengths could occur in the same direction. Squared radii are used everywhere.

## A joint kernel

Fix $T$ near 0.1 and $X$ the lines with squared lengths $s\le1+T$. Any two distinct $x,y$ in $X$ give a pair of lines in one nonzero class modulo $2L$, with squared lengths
\[
 a=s_x+s_y-2\sqrt{s_xs_y}|t|,\qquad b=s_x+s_y+2\sqrt{s_xs_y}|t|,
\]
where $t$ is the normalized inner product. This is a bijection onto the pairs $v,w$ in each class for which both half combinations are in $X$. Every pair in a class of lengths squared at most $2+T$ has this property. If $a<2$ then $a$ is unique in the class. In particular every partner $b>2+T$ can contribute its negative radial value **once**.

Take $H(s)=2N e^{-8s}P(16s)$ with nonnegative Fourier transform and $H(s)\le0$ beyond $2+T$. For nonnegative multipliers $\beta_i$ and integer $u_i\ge1$ put $v_i=(u_i+1)/2$. For $T_i\le T$ write
\[
 W(s)=\sum_i\beta_i(v_i{\bf1}_{1\le s<2-T_i}+{\bf1}_{2-T_i\le s\le2+T_i}).
\]
Its cost on a class is at most $\sum_i\beta_i(v_i+\binom{k_i}2/u_i)$ where $k_i$ counts its lines through squared radius $2+T_i$. A multiple of the independent first weight of residue.md may be added when its tail fits inside $2+T$.

Seek a kernel $F(r,s,t)=-\sum_j B_j(r,s)P_j^{(16)}(t)$ with positive semidefinite radial coefficient kernels $B_j$ for even $j\ge0$. Augment $B_0$ with one index $*$ for a fixed scalar coordinate. Then
\[
 \sum_{\{x,y\}\subset X} F(s_x,s_y,t)\le \tfrac12 B_0(*,*)
   +\sum_{x\in X} D(s_x),\qquad
 D(s)=B_0(*,s)+\tfrac12\sum_j B_j(s,s).
\]
The following conditions suffice.

* $H+D{\bf1}_X\le W$ for $1\le s\le 2+T$.
* On every pair in $X$, $F\ge\sum_{i:b\le2+T_i}\beta_i/u_i$.
  If $b>2+T$ and $a<2$, this constraint may be replaced by $F\ge H(b)$.
* One may further subtract $\lambda(a)/M(a)$ from the required lower bound on $F$ whenever $a<2$, provided $H(a)+D(a){\bf1}_X+\lambda(a)\le W(a)$, $\lambda\ge0$, and $M(a)$ dominates the number of partners $b$ mapping to $X$.

To check, sum the lower bounds for $F$ and use the parity inequalities on $W$. Every positive pair charge is counted, every negative long contribution used at most once, and the total correction from $\lambda$ costs at most its allowance at the unique short line. Thus the budget per nonzero residue class averaged over classes is $\sum_i\beta_i v_i+B_0(*,*)/(2N)$ plus the optional independent weight. With a first weight supported beyond $2+T$ one must use $H(b)-W_{\rm first}(b)$ for the negative correction and enforce $H\le W_{\rm first}$ beyond $2+T$.

## Tests

Start with two to four radial basis functions in the extra variable $s-1$, degrees 6 to 10 on the sphere and exchange samples on the pair inequalities. Try subsets of the new corrections and compare to 0.018294781946800. Check any fitted kernel on **whole** pair regions before drawing conclusions. Search uses floating point with independent exact verification to follow. Candidate ways to obtain $M(a)$ include projecting the possible $b$ vectors perpendicular to the short line and using an antipodal spherical bound. Their squared lengths are at most $4+4T-a$ and $|v\cdot w|\le T$.

## First full-domain check

The correction from the longer line applies whenever $a<2$, including the positive range of $W(b)$. Use $H(b)-W(b)$ in every such pair **in addition to** its charge. This difference is nonpositive by the one-variable comparison, since $b>2>1+T$. It can be taken once per long line, because the class contains at most one line below 2. Thus include both terms on overlap. No allowance is taken for $a=2$. In partner_check.py the kernel called $K$ equals $-F$ above. The first certificate has no pair charge and uses just the independent first weight. The new partner correction alone gives an upper comparison below 0.016177737104277.
