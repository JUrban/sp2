# Independent audit of the local bounds in dimensions five and seven

I checked [the D5 argument](../a44/d5/README.md) at `59e6e28` and [the localized D7 argument](../a45/d7/LOCALIZED.md) at `6c3d19d`, including the signed corrections, overlap comparisons, transfers and passage to the supremum of packing densities. I found no mathematical error requiring a change. The two exterior estimates are **period averages** and suffice in exactly that form.

The [independent calculation](local_counts.py) reproduces the advertised endpoints and also certifies slightly stronger ones using more of the existing margins. Gains below are in millionths of volume per site. The density entries are strict upper bounds.

| Dimension | Gain used | Crop alone | With exterior estimate |
|---|---:|---:|---:|
| 5, as stated | 5000 | 0.504195709626984 | 0.504191676061307 |
| 5, same witnesses | 5016.60 | 0.504194907935600 | **0.504190874376337** |
| 7, as stated | 1350 | | 0.316145255100659 |
| 7, same witnesses | 1358.44 | | **0.316145076917318** |

Use python-flint with assertions on. The external Li certificate must be in the same [local path](../a44/core.py) as for the original D5 run. Run from the project root.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 10 venv/bin/python -B sprint/a32/local_counts.py
~~~

[Replay](local_counts.log). The script reads certificate data directly, with no verifier imports. It independently checks the matrix corrections, final count combinations, D5 graph polynomials, D7 count cutoffs, D7 Fourier signs, cancellation coefficients and endpoint arithmetic. All decisions use integers or exact rationals. The log uses decimal approximations only for display. I reviewed the original local polynomial and geometric comparisons and use their successful interval checks as inputs. This script does not independently rerun those subdivisions. The other inputs are [the D5 signs and cap estimates](../a44/README.md), [Hesse's pinned local certificate](../a45/d7/README.md#certificate-attribution), and the [D5](../a19/README.md) and [D7](../a05/README.md) exterior estimates, previously [independently checked](../a39/README.md).

## Dimension five

### Signs, triangles and shells

Let $U_x$ be the cap-union volume, and write $J_x$ for the third Bonferroni sum less $U_x$. Before any terms are discarded, the identity from [Li, Theorem 6.3](https://github.com/Felpix-Studios/sphere-packing/blob/7c17998e895690854512d486e44a824a00c4ee59/preprints/D5-D7/paper.pdf) is
$$
 t/2-U_x=Q_2+\sum_j Q_3(Y_j)-\sum D-\sum P-\sum T+J_x .
$$
Here $P$ already includes the **negative** pair volume and $T$ the **positive** triple volume. The cap union in a star depends only on distances below $2.6$ up to null sets. The fourth radial basis block ends at $2.602$ only for rescaling the basis. Li's nested angular cutoffs at $2.14,2.25,2.50$ exclude equality.

Multiply all volumes by $10^6$ for the following checks. I verified the [triangle transfers](../a44/d5/priced.py) by grouping unordered triangles of actual centers before any choice of angular subset or mark.

* On a triangle with sides $N,N,M$, the $NN$ pair keeps $q+W$ and funds $r$ at each other corner. Both $NM$ cosines exceed $.495$, since the minimum occurs at incident lengths $2,2.01$ and opposite length $2.01$. The direct $p-r$ comparison thus suffices. In the $NN$ check for a middle row $[l,h]$ the cosine interval is contained in $[\alpha(2,2,h),\alpha(2.01,2.01,l)]$, where $\alpha(d,e,t)=(d^2+e^2-t^2)/(2de)$. Only the limiting upper endpoint $.5$ of the first row coincides with a charge cut. The two price formulas there agree. No singleton at the jump of $W$ at $.46$ is omitted.
* With sides $N,M,M$ both $NM$ cosines exceed $.34$. The two direct payments of $p+60$ finance the entire $MM$ charge in addition to the two $NM$ charges. For one middle side below $2.06$ and the other at least $2.14$, the shorter middle side pays $p+120$ and the longer pays $p$. At either threshold the row beginning there is used. The extra angular bands for the first two rows are backed by the direct test for $p+120$ plus the extra amount.
* All other paid corners are covered locally. In particular every required transfer has all sides below $2.6$ and exists also in finite sets with boundary sites. The combined $NN$ price is nonnegative even where $q<0$. Consequently directions outside a chosen subset can be dropped together with their full $q+W$ prices.

In the wide angular trial, a mark uses only 60 below $-.82$, freeing 20. The positive-side reduced charges above $.495$ free 49 and 82 in rows zero and one. The respective cosines are less than $.5075$ and $.51$, so the price above $.5$ costs at most 45 and 60. The intervening price bands, including the cut endpoints, fit the extra amounts. With two marks, another 110 suffices for their mutual angular price.

### Angular and clique accounting

The [regular triple estimate](../a44/d5/METHOD.md) is valid also for the stated wider sets. In every such triple $\sum e_i\le.05$, $e_i\le.03$ and any two excesses sum to at most $.04$. For the regular cube, $B_+\le E/2$ gives $\sum |T_{ij}|\le2Z$ over ordered indices. The contraction uses $\|H_0\|_\infty=2.5$ and $\|T\|_\infty\le.02$. The bound on $H_0 b$ follows componentwise from the displayed identity in that proof. The comparison $q\ge(1-20.2Z)q_0$ is sufficient even when its right side is negative. Both arguments of $F$ are nonnegative, and their possible downward change is at most $(.5+.19\cdot20.2)Z q_0$. Multiplying by $3/5$ and averaging yields the stated $5.206 Z$ bound. This avoids evaluating $F$ at any negative argument. The loss of at least $515 Z$ in the upper volume bound precisely covers the possible increase in Li's polynomial, leaving more than $.177$. The zero-volume test with weights $5,5,2$ uses $1.69\cdot85.2=143.988<144$.

In the signed angular inequality the three-index sum divided by six contributes one $W$ per distinct unordered triple, one $W(1,u,u)$ per pair, and $W(1,1,1)/6$ per index. The added full ordered pair sum divided by two costs half the sum of its coefficients per index. This gives exactly the formula for the gain in [angular.py](../a44/d5/angular.py). The corrected Legendre blocks are usable only on whole shells. Each call with a nonempty borrowing list meets that condition, including both wide trials and the first-shell case with all middle lengths at least $2.14$. At 45 near directions with no borrowed matrix, averaging the free 44-direction trial and multiplying by $45/43$ counts each pair once, and each triple with coefficient $42/43$. The omitted triple weight is nonnegative.

For [the clique bound](../a44/d5/README.md#cliques-and-pair-prices), clipping the projected argument below the new threshold avoids evaluating a harmonic sign outside $[-1,1]$. At one anchor, an active projected cosine implies $u\ge.46^2+(4\cdot.12-1)/3>0$. At two anchors the derivatives in [the projection calculation](../a31/CLIQUES.md) have the required signs and sizes for the enlarged range since $.32\cdot.395/.8<.25$ and $.395+.32\cdot.395/.8<.648$. The ordered count multiplicities $18$ and $144$ apply to each tested pair. At two anchors a fixed incident unordered edge has two orientations, at most nine choices for the other anchor and at most eight choices for the other tested point. The integer tangents use $(r-14)(r-15)\ge0$ and $(r-6)(r-7)\ge0$. At multiplicity five the Bonferroni excess is four, and subtracting one volume for each complete five-clique suffices. The factor $7/5$ on this subtraction follows by counting extensions and the five possible omissions. This justifies using $2.383/24$ per ordered four-clique and $28\cdot2.399$ on its error in the [sharper cap estimate](../a44/SHARP.md).

### Count combinations

Each marked radial comparison is a separate completed square for the **same** $Q_2$. Averaging over $b$ marks, with the multiplier $b$ on incident payments, uses each marked-to-unmarked pair once and each pair of marks twice. The subtraction $120\binom b2$ is sufficient. The radial $20000\mathcal E$ offsets the clique cost. For $n>46$ that cost refers only to the 46 selected directions, so using the full radial excess is safe.

The independent checker computes each affine radial expression from the raw matrix inverses, with no use of reported gain values. It enumerates $n=0,\ldots,46$ and all unordered mark rows. At $46$ it checks the slopes for extension to larger $n$. Four marks represent arbitrary $m\ge4$ by nonnegative slope in the number of unmarked middle sites. The minimum occurs with no marks and 45 near directions, exceeding $5016.6066$. The smallest marked case has $n=44$ and two marks in row zero, exceeding $5021.6257$.

## Dimension seven

### Which gains survive the assembly

Use [Hesse's expansion](https://github.com/janahesse580-star/sphere-packing-7d/blob/cdcbd96729f96af0f2a95ff294624ad380a4825d/paper/energies.tex). The residual after the full pair price is
$$
 \Pi_{ij}+H_x-P_s-\sum_{l\ge s}(N_l-2)p_l(u_{ij})\ge0.
$$
After paying for the triples there are also $(N_l-n_l)p_l$ per pair in $I_l$. These sources are separate. At $s=0$, $u\le.05$ gives squared opposite length at least $7.6>2.546^2$ and $H_x=0$. Hence the first source covers the positive part of [the pair correction](../a45/d7/PAIRS.md), so distributing a signed correction at denominator 142 is safe. Each first-shell pair occurs $n_0-2\le142$ times. The other source covers the positive-deviation terms with ratios $229/183,35/183$ in the few case, or $224/188,30/188$ in the many case. The ratios $35/183$ and $30/188$ apply only to triples in $I_1$.

For [the nested signed sums](../a45/d7/NESTED.md) the exact repeated-index polynomial is available directly from the Chebyshev column $P$ with its degree truncated for each block,
$$
 3f(u)=2 P(1)^\top C_0 P(u)+
 \sum_j(1-u^2)^j P(u)^\top C_j P(u).
$$
Writing $J=(n-2)/(m_b-2)$ yields $J a=f+(J-1)f_0+\sum_{l>0}h_l G_l$. This explains the constant correction per pair and the charged diagonals. Both nested corrections are allowed together by the $1/10,9/10$ split of the radial matrices and their distinct angular blocks. The checker uses $M\lambda+h_l v^\top A_l^{-1}v>0$ for the rank-one tests, exact polynomial basis changes for the angular blocks, and an independent uniform-sphere integral to check $f_0$.

The [localized change](../a45/d7/LOCALIZED.md#extra-localized-matrices-for-the-many-case) excludes the anchor from the projected indices. Its two-index term is therefore $A(u,u,1)/3$ with no $P(1)$ term and no singleton. Each first-shell pair is restored exactly once by the denominator $n_0-2$. Testing denominators 69 and 142 is valid for either sign of the polynomial. The original degree-zero lower bound survives because $C_0$ is separately positive, and the localized matrices are distinct from the nested ones.

In the [overlap shortcut](../a45/d7/ENVELOPE.md), for nonpositive deviations the true positive-volume region has $h<.24$. Then the sign of the centered numerator $6(.12-d)-d^2-3.24h$ gives the shorter cut, and $D\ge.5+h/2-h^2\ge.5$ on that region. The code still checks the zero-volume inequality on the full initial box. On the mixed regular cube the weaker $q_+,L_+$ and $Y_-=0$ have the correct directions. The integer determinant multiplier in the tighter traversal has absolute combined size below $10^4(2^{48}+10^6)+10^7\cdot10^{11}<2^{63}$. The shifted comparison with the dummy $.001$ cancels exactly.

I recomputed the two nested count minima by fixing $n_1$ and minimizing on $n_0\le n_1\le n_2$, subtracting the tolerances according to the actual largest shell. They occur at $(70,145,146)$ and $(113,138,138)$. The resulting gains exceed $1380.5042$ and $1358.4460$. The low and high ranges exceed $1383.5806$ and $1389.7841$. These cases exhaust all nested counts.

## Passage to arbitrary packings

Use unit balls and saturate a cubic period $a>4$. Let $m$ be the number of representatives, $\rho=m/a^d$ and $V$ the unit ball volume. The union of radius-$R$ crops agrees up to null sets with the union of the Voronoi cells intersected with their respective balls of radius $R$, by choosing a nearest site. The exterior results bound the total cropped volume per period above by $(1-p)a^d$, at squared radii $1.69,1.62$ and $p=8\cdot10^{-6},915\cdot10^{-6}$ respectively.

**D5.** Let $C=1.3^5V-t/2+g/10^6$. The triangle argument gives a lower bound $C$ per site after summing over a finite set. Apply it to the $mk^5$ centers in $[0,ka)^5$. Their crop union is a subset of the full periodic crop union in $[-a,(k+1)a)^5$. Thus
$$
 Cmk^5\le(1-p)(k+2)^5a^5.
$$
Letting $k$ increase gives $\rho V\le (1-p)V/C$. This does not require the redistributed gain to hold in each original cell. The crop-alone bound uses $p=0$.

**D7.** Retain the cropped volume on the left in [Hesse's assembly](https://github.com/janahesse580-star/sphere-packing-7d/blob/cdcbd96729f96af0f2a95ff294624ad380a4825d/paper/assembly.tex) until after summation. A local gain $g$ increases the constant **per site** by $g/10^6$. The potential is nonpositive beyond the cutoff, so extending the neighbor sum preserves the lower bound. Each eligible unordered triangle modulo translations has three marked orbits, with one translate per marked orbit whose marked vertex is in the half-open cube. No nonzero translation fixes a finite triangle. The three transfer constants sum to zero and the three slope coefficients agree, so the $H_x$ contributions cancel. Poisson summation of the full periodic potential contributes at least $m^2\widehat g_{\rm pot}(0)/a^7$. Only the $m$ self terms at zero displacement are removed. Consequently
$$
 \rho\big(V R^7-\theta-L_{\rm tail}-g_{\rm pot}(0)+g/10^6\big)
   +\rho^2\widehat g_{\rm pot}(0)\le1-p.
$$
Both coefficients are positive. The checker reconstructs the Laguerre polynomials by recurrence. To test polynomial positivity on $[0,\infty)$ it uses $x=z/(1-z)$ and multiplies by $(1-z)^D$, giving Bernstein coefficients $p_j/\binom Dj$ from the powers of $x$. This checks both the Fourier sign and the spatial tail. At each displayed D7 density divided by $V$, the quadratic exceeds $1-p$ strictly. The rational checks enclose $\pi$ by Machin's identity with alternating series tails and square roots by integer floors.

Finally apply [the periodic reduction](../../flags/README.md#1-geometric-setup) in either dimension. A cube of side $b>2$ repeats at period $b+2$ with separation preserved. Adding orbits until saturated takes finitely many steps by the volume bound and can only increase the center count. If $W$ is the exact periodic density ceiling, the original center count is therefore at most $W(b+2)^d/V$. Cover the ball of radius $L+1$ by grid cubes of side $b$ meeting it. The fraction occupied inside the radius-$L$ ball is bounded by
$$
 W(1+2/b)^d\big(1+(1+\sqrt d\,b)/L\big)^d .
$$
First send $L$ to infinity and then $b$ to infinity. This holds uniformly over window centers and packings. The exact ceilings are strictly below the printed decimals, so strictness survives the supremum.
