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
## 02:57 finite correction

Discard at most $2/k$ per X-class before using its arc. In fact take all but the first and last of its distinct projections. If $m>2/k$ the minimal arc containing them all was unique, of width $p\le1/2$, and the minimal arc on the other side has width $q<1/2$. All cross phases of the arcs are in the target semicircle. Smooth each projection uniformly on an interval of width $1/k$. The retained X projections now occupy at least $m-2/k$ inside the concentric arc of width $p-1/k$. On the Y side use all projections, in the arc of width $q+1/k$. Smoothing decreases the mean cosine on the first side, and discarded cosines were nonnegative. Thus the product in the weighted table yields
$$
   \sqrt m\,r_{a,\chi}\sqrt n\,\sin\pi(p+q)
      \ge c (m-2/k)^{3/2}m^{-1/2}n \ge c(m-3/k)n.
$$
This gives the simultaneous estimate for all order at least $k$ with $(F-3C/k)_+$ in place of F. It only uses finite harmonic analysis. For infinite order use absolutely continuous subprobabilities dominated by Haar measure. For the arithmetic application all orders are finite by onegrid.

## Target on denominators

Start at the part of mass at least 12 with common Gram denominator $b=2L_{17000}$ from four. Saturate its difference lattice $M_0$ to $M=2K^*=M_0+2M_0^*$ where $K=M_0\cap2M_0^*$. Then $D=[M_0^*:M_0^*\cap M_0]$ is below 600 by the two phase estimates, so $D$ already divides b and $b G_M$ is integral. Pass first to $M/L_{128}$ to lower the outside mass to about 0.6. Next absorb orders through 1024, lowering to below 0.098. These are arbitrary refinements, not recomputations with a new packing. The period K scales in the reverse direction.

For the resulting mass greater than 15.9, the quarter completion theorem gives some class of relative upper density greater than 0.25039 unless all squared distances are integral or we already lie in one eighth of an even unimodular lattice. Thus the outside characters of even order at least 8192 are pairwise positively correlated as semicircle signs and must have the same cyclic two-primary subgroup. Three distinct up to sign then have vanishing triple product. If all pair correlations are at most 1/3 plus a small error this is impossible, by the strict margin in 0.25039. Test the sharp two-arc comparison for finite cyclic groups. Absorb the remaining small binary exponents by a single lattice dilation. At mass above 15.982 the onegrid argument bounds every large remaining order, with some freedom in the numerical cutoff. Also look for a proof controlling odd orders along the same lines.
## 03:00 simplification

The analytic estimate uses $c^2=12$ with room. After the concavity step $p=m$ or $p=1/2-n$, the ratio squared decreases on fixed rays $(m,n)\mapsto(zm,zn)$ until $m+n=1/2$. Both cases now give the same condition $\operatorname{sinc}^2(\pi m)\ge12m(1/2-m)$. Bound the left side below by its value at $\sqrt{10}m$ and the expansion through degree six, giving at least $1-10m^2/3+18m^4/5$. Use the tangent to the fourth power at $1/3$. The difference quadratic has discriminant $-4/25$.

The character count at density 0.25039 may be skipped entirely. Rerun the latter part of onegrid at $m=31.79$ assuming $F_X\ge15.896$ and $\operatorname{ord}(t+K^*)\nmid L_{65535}$. In the circle proof one may use any ambient even lattice $L$ containing the actual even subset after translation. It need not be generated by the actual subset. Use $K\subseteq L$ generated by the periodic even union. Thus weight $28.96$ is again impossible. At the coordinate test the order against the integral-coordinate sublattice is at least $32768$, sufficient for the simple proof. Treat $D=64$ alongside 4 and 16 by the root count, giving $A_1^{16}$ with a glue word separating two axes. Replace $5.5$ by $1.5+\max(h/8,h/(3(h-25.6)))$ in the final estimates on short intervals.

Use [finitebands](../finite/finitebands.pdf) Lemmas 3 and 4 for the starting part of mass above 11.99 and the finite union of translates. Thus the new proof can handle infinite orders from the start as well and is independent of the actual onegrid theorem. Use its lemmas for the completion. Target denominator divides $2L_{17000}(L_{127} L_{1023}\cdot 2L_{65535})^2$, hence no prime above 65,535 and at most 77 factors of two.
