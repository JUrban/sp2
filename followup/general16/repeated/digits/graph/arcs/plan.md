# Can we control all high exterior characters at once?

January 1, 02:55 UTC. In [onegrid](../last/README.md) the loss to the last exterior shift is eliminated. The absolute denominator there is far beyond any tractable number. Try to get a uniform reduction over the characters without a ladder.

Write $P$ for the original packing after the rationality result and mass for 256 times number density on a common sequence of balls. For a full lattice $K$ with $Q(K)\subset2\mathbb Z$ ($Q(x)=|x|^2/2$) let $M=2K^*$. Put $X=P\cap M$ of mass $F$. For every nonzero character $\chi(t)=t\cdot y/2\bmod1$ of $K$ coming from some other site $y$ put $B_\chi$ equal to the full outside mass in $y+M$. Write $\lambda=256/\operatorname{covol}K=1/\sqrt{|M/K|}$. In each $a\in M/K$ write $m_a$ for the fraction of $a+K$ occupied by X and $r_{a,\chi}$ the modulus of the **mean** of this character on its occupied sites. Parseval gives
$$
   \sum_{\chi\ne0}\lambda\sum_a m_a r_{a,\chi}^2\le C-F,\qquad
 C=\lambda\cdot\#\{a:m_a>0\}\le258
$$
by the second harmonic bound on the periodic completion. Our goal for each large-order character is a bound $c^2 F^2 B_\chi\le \lambda\sum_a m_a r_{a,\chi}^2$ with $c^2$ near 12. Summing would make the total outside mass at most $(258-F)/(c^2 F^2)$ even if there are thousands of such characters.

## The continuous argument

At fixed $\chi$ write $n_b$ for the occupied fractions in $y+b+K$ on the other side. The projections of occupied sites in $a+K$ and $y+b+K$ on the character circle fit in arcs of widths $p_a\ge m_a$, $q_b\ge n_b$ with $p_a+q_b\le1/2$. Centering the target semicircle and the two arcs gives a matrix of real parts
$$
    \Re z_a e^{-\pi i a\cdot b} z'_b\ge\sin\pi(p_a+q_b)
$$
with fixed unit factors. This follows as in the ordered comparison of [finitebands](../finite/finitebands.pdf). For $m=m_a,n=n_b,p=p_a,q=q_b$, the mean character modulus $r$ on the first arc is at least
$$
   \operatorname{sinc}(\pi m/2)\cos\pi(p-m/2)
$$
by moving all mass to the endpoints symmetrically at density one. Here sinc is sine divided by argument. Numerically
$$
 r^2\sin^2\pi(p+q)\ \ge\ 12.24\,mn .
$$
Indeed minimize first with $q=n$, then use log concavity in $p$ so we can take $p=m$ or $p=1/2-n$. Numerical minimum near $(m,n)=(0.314685,0.185315)$. For any valid $c^2$ take weights $\sqrt{m_a}r_{a,\chi}$ and $\sqrt{n_b}$ in the character table inequality. This proves the goal.

## Finite characters

An order $k$ loses $1/k$ on each arc width. Some projections can consist only of one or two antipodal points. Drop the classes at small $m_a$ before using the inequality above. In particular if $m_a>2/k$ and $n_b>0$, any arcs for the second must be strictly shorter than a semicircle and be unique. For a single second phase, choose an arc of the first which may have both endpoints and length exactly one half. Its midpoint relative to other second sites must be checked. For $p_a$ near one half the lower bound on $r$ may have to use the exact finite count. Look for an error depending on $m_a k$, or a loss of at most a fixed number of projections per class. Then absorb characters of order below a fixed $k$ into a larger lattice. This proof aims also to explain why it is the low orders and endpoint coincidences that matter on the road to sharpness.
