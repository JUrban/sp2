# Can the lift bound hold at every binary exponent?

January 1, 2027, 00:21 UTC. Question for the [selection argument](../fourth/third/selections.pdf). This is an experiment toward removing the arithmetic hypothesis on the complementary bands.

Use an even lattice $U$ of odd determinant in dimension $D$ with half norm $Q$, working also for indefinite forms. On unscaled representatives modulo $2^{j+1}U$ require that every difference has $Q$ in the same **closed** half $[0,2^j]$ or $[2^j,2^{j+1}]$ modulo $2^{j+1}$. On scaling sites by $2^{-j/2}$ this is a common weak sine sign on squared distances.

For two occupied residues $A,B$ modulo $2U$ with $Q(a)$ odd for $a=A+B$, let $S_A,S_B$ count the occupied prefixes modulo $2^j U$. The hoped-for bound is
$$
                     S_A S_B\ \le\ 2^{(j-1)D}.
$$
The last lift at digit $j$ already costs a factor two per independent conflict, since the sign of a nonendpoint switches on toggling the corresponding bit. This product estimate would keep those factors without accumulating another loss at every digit. The first three exponents work by [Lemma on lifts](../fourth/third/selections.tex). Test the higher cases on small planes before attempting an induction.

## A split at the middle

For $j=2h+1$ call bits $1,\ldots,h$ low and $h+1,\ldots,2h$ high. Digit zero is the binary label. On each side form a tree of low digits. For a path ending at $y_0$ let $D_{B,i}$ be the span of the differences of digit $i$ above the fixed first $i$ bits along the path. Set $d'_{B,i}=\dim(D_{B,i}+\langle a\rangle)$.

Fix low digits on side A and condition on $Q(x-y_0)\bmod 2^j$, at cost at most $h$ bits. If two such sites first differ in digit $j-i$, their leading difference $v$ is perpendicular to $a$ and to $D_{B,i}$. Indeed all $y$ with the common first $i$ bits give a mixed difference divisible by $2^j$. The row difference against $y_0$ is already zero modulo $2^j$, so against $y$ it also vanishes modulo $2^j$. The sign on odd entries now gives vanishing modulo $2^{j+1}$ against both, proving the orthogonality. Thus for each phase there are at most $2^{hD-\sum_i d'_{B,i}}$ high prefixes. Take a maximizing low path on B.

Every low digit with $a\notin D_{A,i}$ saves a bit on the other side of the accounting. If $a$ occurs as the difference of two low choices at $i$, fixing either choice forces one bit of digit $j-i$ conditional on its predecessors, by the internal test against the other choice. This uses $2i<j$ and odd $Q(a)$. At $h=1$ it pays for the phase bit. At larger $h$ it needs care. Earlier high choices might encode later phase bits, and conditioning on the whole phase at once already counted the bit $v\cdot a=0$.

## Fourier alternative

For $x=x_0+2^{h+1}u$, $y=y_0+2^{h+1}v$, the phase is
$$
  Q(x-y)/2^{j+1}\equiv Q(x_0-y_0)/2^{j+1}+
         (x_0-y_0)\cdot(u-v)/2^{h+1}\pmod 1.
$$
The two sets of lifts project on the frequency $x_0-y_0$ to arcs of total length at most half a circle. For a fixed $x_0$ the frequencies are distinct as $y_0$ varies. Bessel bounds the sum of squared Fourier means of the lifts by the reciprocal of their occupied fraction. One mean must be large on each pair of low choices. The hard case is when the other is small due to concentration near opposite ends of a semicircle. The second harmonic helps, but combining it with Bessel loses multiplicities. This is the finite-order counterpart of [the irrational estimate](../cross/offset.pdf).
