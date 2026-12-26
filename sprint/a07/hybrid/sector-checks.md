# Checking the ordered charges

This verifies the estimates used in [the sector proof](sectors.md). Run the following in this directory with assertions, NumPy and python-flint.

```sh
../../../venv/bin/python -B interior.py
../../../venv/bin/python -B verify_ends.py
../../../venv/bin/python -B arms_check.py
../../../venv/bin/python -B tight.py
```

All variables for lengths are squared. The [kernel](kernel.py) uses input grid $U=2^{20}$ and output scale $10^9$ for both angles and twice-areas. Arb at 96 bits encloses scalar functions before taking directed integer endpoints. Angle budgets use a lower-rounded $\beta$. A radius-square integral runs from $5/18$ to $T=25/64$ in 512 equal subintervals. Each upper bound on the integrand is formed by using the right endpoint for positive shadows and the left endpoint for negative ones. The fixed-point sums fit in signed 64 bits, with final rational operations on Python integers. The check subdivides unresolved boxes at the midpoint of the widest input interval in grid units. All bounds below use the original units.

Let $G(x,y,c)=\arccos((x+y-c)/(2\sqrt{xy}))$ after clipping the cosine to $[-1,1]$. It bounds angular separation below for squared gap at least $c$. On a rectangle of squares use the smallest value at the four corners. This suffices since the cosine in either positive radius is of the form $ar+b/r$ with $a>0$, having no interior maximum. For $S$ sites, codes $0,6,7$ in the scripts indicate the integral, type 5 and type 6 possibilities respectively. Elsewhere code 0 denotes an anchor, and codes 1 through 5 always denote the five unselected types.

## Internal gaps

[interior.py](interior.py) bounds angular separation of $S$ sites by $g>0.573$ from below, and from each possible end type $i$ (including anchors) by $d_i$ from below. Use rectangle minima on the entire indicated ranges for these bounds. At most twelve $S$ sites are possible since $12g>2\pi$. For a gap with $n\ge1$ such sites, one lower bound is
$$
 d_i+d_j+(n-1)g.
$$
Another is $G(x,y,c(i,j))$ from the endpoint squares. Take the larger bound $u$ on each box, using just the latter if $n=0$. The ordinary lower bound on $E$ is
$$
 \beta u-2n C(3/2)-\int [f_x+f_y-u]_+\,dt
$$
with lower $x,y$ in the integral. The script checks the table thresholds and the stronger bound $0.018$ for $45$ with $n>0$. [arms_check.py](arms_check.py) checks the conditional $35$ bound and also $E_{54}\ge0.018$ for squared gap lower bound $3/4$ in place of $1/4$. The latter applies unless the two labels are complementary, since their Hamming distance is odd.

## End gaps

[ends.py](ends.py) bounds the potential $P$ of preceding $A$ sites separately for types $j=1,2$. Write $x$ for the square of the first $B$, of type $i$. Use
$$
 P_j=\sup_{h_j\le y<4t}\left(f_y(t)-G(x,y,c(i,j))\right).
$$
For active $y$ the derivative in $y$ has the sign of
$$
 (1-\sqrt{c(i,j)/t})y+c(i,j)-x,
$$
as in [the short-disk proof](empty.md). The triangles are nondegenerate on the relevant rectangles. Since the coefficient of $y$ is negative, one can stop at an upper endpoint where this expression is already negative for the smallest $x$ and $t=T$. Subdivide from $h_j$ in steps $1/256$ up to that stopping point. Use the smallest $y$ for each upper shadow and the rectangle minimum for $G$. Inactive arguments can be included with zero shadow in taking these upper bounds.

Apply the same lower angle tests as in the internal calculation for the end gap $\theta$ at anchor square $s$. For type 3 use the potential $\max(P_1,P_2)$ and drop the anchor clipping, giving the lower end estimate
$$
 \beta\theta-C(s)-2n C(3/2)-\int[\max(P_1,P_2)+f_x]_+\,dt.
$$
When checking the stronger claim for $x\le15/16$, restore the clipping by replacing $f_x$ with $\min(f_x,\theta-f_s)$. Starting at the angular lower bound, take eight widths $0.025$, using upper angles in clipping and lower angles in the budget. For all larger angles drop clipping. This stronger check is only needed with $n=0$.

For $i=4,5$, the checker uses the clipping minimum only on subintervals starting at $t\ge1/3$. Dropping clipping on all earlier subintervals is safe. The resulting integral cost can increase by at most $(T-1/3)\Delta$ under an angle increase $\Delta$ with fixed potential, since the minimum and positive part are 1-Lipschitz. As $T-1/3<\beta$, it suffices to evaluate at the angular lower bound even when this has already been rounded down.

For potential 2 split into two cases. Without any preceding type 2 in the sector, use
$$
 f_{1/2}(t)-\theta-\min G(s,y,1/2)
$$
instead of $P_2$, minimizing on the anchor box and the entire type 2 range. If a preceding type 2 lies in the sector, impose the additional angle lower bound
$$
 \theta\ge\min G(s,y,1/2)+\min G(x,y,c(i,2))
$$
and apply the unrestricted $P_2$. In either case use the larger of the two potentials. In the promoted case replace $f_x$ by $-f_x$ and additionally deduct $C(x)$ at this end. [verify_ends.py](verify_ends.py) checks all claimed end bounds.

## Combining the gaps

Write $T_i^*=\lfloor a_i U\rfloor/U$ for $a_4=1.18$, $a_5=1.27$, and $T_H^*$ for the analogous rounding of $1.1$. The [combined checks](arms_check.py) can assume no $S$ sites on the gaps concerned, since otherwise the earlier bounds suffice. In detail the following are checked.

* $F_4+E_{45}\ge0.0011$.
* For end type 5 square $X>T_5^*$ or adjacent type 4 square $Y>T_4^*$, the better choice of ordinary and promoted cost gives $F_5+E_{54}\ge0.00055$. For the two-entry list the sum including $F_4$ is also nonnegative. For promotion use
$$
 E_{54}^{\rm prom}\ge\beta u-C(X)-\int[f_Y-f_X-u]_+\,dt.
$$
* With $X\le T_5^*$, anchor square $s\ge T_H^*$ gives $F_5\ge0.002$. Otherwise for $\theta\ge1.26$ use $F_5\ge-0.0002$. Both suffice since $E_{54}\ge0.0008$ and $F_4\ge0.000535$ for $Y\le T_4^*$.

## Tight calculation

It remains to consider promotion with $X\in[1.25,T_5^*]$, $Y\in[1,T_4^*]$, $1\le s\le T_H^*$, $\theta<1.26$, no $S$ charges and complementary labels. Put $e=X-1.25$. By [tight.py](tight.py) a preceding type 2 inside the sector is impossible and any outside type 2 has angular distance larger than its shadow. The derivative test for type 1 is negative, so we can use $P_1=f_{1/4}-G(X,1/4,1)$. The two relevant signed overlap integrals are bounded by
$$
 \int[f_y-f_X-G(X,y,c)]_+\,dt
$$
for $(y,c)=(1/4,1)$ and $(Y,1/4)$. Here $u$ has only been decreased in the integral, keeping the actual $u$ in the budget. Each integrand increases up to $t=X/4$ and decreases thereafter, by differentiation. Both vanish outside $[0.29,0.33]$ by the endpoint checks in [tight.py](tight.py). At $e=0$ the two peaks are zero since $1.25-y\le c$. At fixed $y$ the derivative of the unclipped peak is
$$
 \frac{\sqrt y}{2X\sqrt{X-y}}+
 \frac{X-y+c}{2X\sqrt{4Xy-(X+y-c)^2}}.
$$
It is less than $1.2$ for the first pair and $2$ for the second. For example, the second radical is above $0.99$ for both pairs by concavity in either variable and the corner test. Thus the sum of integrals is at most $0.128e$.

For the other terms use
$$
 \beta(G(s,X,1.25)+u)-C(s)-2C(X).
$$
Since $-C'(x)=\sqrt{4T-x}/(4\sqrt x)$, this is minimized at $s=1$ and increases at least $0.19e$ from $X=1.25$ at fixed $u$. Indeed both absolute partials of $G(s,X,1.25)$ are below $0.4$ by the displayed derivative formula's second term with appropriate arguments, and $-2C'(X)>0.23$. At $s=1$, $X=1.25$ the expression equals $\beta(u-u_0)$ for $u_0=\arccos(2/\sqrt5)$, by substituting $C$ and $G(1,1.25,1.25)=\pi/2-u_0$.

This proves the claimed lower bound $\beta(u-u_0)+0.06e$. Since $u\ge G(X,Y,1/4)$, the bound is at least $-0.00050$. Indeed the absolute partial of $G$ in $X$ is below $0.3$, and at $X=1.25$ the smallest angle occurs at $Y=T_4^*$ by the endpoint test in [tight.py](tight.py). This suffices also against $F_4\ge0.000535$ when the list length is two.
