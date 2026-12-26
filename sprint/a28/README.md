# Referee audit of the finite weighted packing bounds

I checked [a06](../a06/README.md), [a03](../a03/README.md) and their [weighted projection input](../../weighted/README.md) for all 4,000 dimensions from 97 through 4096. The CSVs are those at revision `390e5ab`. Every row uses the odd branch. The finite argument is independent of claims about asymptotic rates, uniform tails, optimality and priority.

## Findings

No mathematical or verifier defect requiring a change emerged in the finite bounds. The endpoint comparison always uses the degree in [weighted/certificates.csv](../../weighted/certificates.csv). The symbol $B$ below denotes that particular unweighted formula. The columns $U_w,U_3,U_6$ are strict upper decimals in the three tables. Each row satisfies
$$
 \Delta_n < U_6 < U_3 < U_w < .323 B,\qquad U_3<.265 B .
$$
In fact each of the first two printed bounds is below the **unrounded** formula for the next table to its right. The quarter-factor comparison holds for $U_3$ from 1054 and for $U_6$ from 182, both through 4096. At dimension 4096 the rederived a06 expression is enclosed by
$$
 (1.192097238878964\pm 10^{-15})\,10^{-726}
 <1.19209723889\,10^{-726}.
$$
The ratio of printed bounds $U_6/U_3$ ranges from $119209723889/1036297325910000$ at 4096 to $291586243453/291692028846$ at 167. The 3,929 nonconstant multipliers start at 168. Against the printed inventory in `59c8f90:results.csv`, the a03 and a06 tables improve 3,878 and 3,880 entries respectively. All dimensions from 225 through 4096 improve for a06.

The independent run certified 3,581,021 strictly positive harmonic coefficients. These lower bounds on the smallest margins summarize the checks closest to zero. Write $E_D$ for the integrated majorant at $v=D$ using that table's normalization and $A$ for the unrounded density formula. The dimension in parentheses identifies the smallest computed lower endpoint.

| Table | Coefficients checked | $-E_D$ exceeds | $U/A-1$ exceeds |
| --- | ---: | ---: | ---: |
| weighted | 1,039,554 | $4.64\cdot10^{-7}$ (2699) | $5.17\cdot10^{-12}$ (241) |
| a03 | 1,037,772 | $1.07\cdot10^{-12}$ (2348) | $5.46\cdot10^{-13}$ (164) |
| a06 | 1,503,695 | $9.30\cdot10^{-9}$ (138) | $5.16\cdot10^{-13}$ (3250) |

- [Replay log](replay.log) covers the original finite verifiers and their audit and comparison programs.
- [Independent checker](check.py) and [full log](check.log) cover all 12,000 witnesses using the original CSVs only. The new checker shares python-flint's Arb arithmetic with the originals. It imports no project code and uses a different calculation for the root bracket, local shape, harmonic coefficients, multiplier sign tests and integrated radial majorant.
- [Printed comparisons](compare.py) and [log](compare.log) use exact rational numbers. The history check alone needs the old git commit.

Run from the project root using Python with assertions enabled and python-flint. The CPU assignment here is specific to the audit machine.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 11 bash sprint/a28/replay.sh
taskset -c 11 venv/bin/python sprint/a28/check.py
taskset -c 11 venv/bin/python sprint/a28/compare.py
```

## From pair integrals to arbitrary packing density

Let $J$ be the final angular polynomial and $H_l=h_lG_l$ the spherical harmonic addition kernels for the probability measure. The addition formula gives, at almost every observation point, the lower bound $[J]_0(\sum_i w_i)^2$ for the ordered sum $\sum_{ij} w_i w_j J(t_{ij})$ if all coefficients are nonnegative. Here $w_i=\log_+(\rho/r_i)$ and $\rho=\sqrt{2/(1-s)}e^{D/(2N)}$, $N=n-1$. Setting the weight to zero at a center has no effect. Absolute integrability follows from boundedness of $J$ on $[-1,1]$ and square integrability of the weight.

If each off-diagonal integral is nonpositive, integrate the lower bound and apply Cauchy–Schwarz on the support. For the $m$ centers in a ball of radius $L+1$ this gives
$$
 [J]_0\frac{(m V_n\rho^n/n)^2}{V_n(L+1+\rho)^n}
 \le mJ(1)\,2 V_n\rho^n/n^2.
$$
The two weight integrals follow by substituting $r=\rho e^{-x}$. The volume occupied inside the concentric ball of radius $L$ is at most $mV_n$. Divide by $V_nL^n$, then take the upper limit to get $2J(1)/([J]_0\rho^n)$. This is uniform in the window center and also works for cubes by enlarging each side by $2(1+\rho)$. No periodicity or density limit is assumed. The ordinary endpoint comparison follows by taking the indicator of the ball of radius $\sqrt{2/(1-s)}$ and $D=0$, since the angle is then everywhere feasible for the sign test $t\le s$ on the intersection.

For center distance $d\ge2$, the cylindrical radius is $r_1r_2\sqrt{1-t^2}/d$. The axial and transverse Jacobian contributes $r_1r_2$ divided by $d$ times that radius. This leaves $(r_1r_2)^{n-2}(1-t^2)^{(n-3)/2}$ times a positive constant on the triangle domain. The substitution $a_i=N\log(\rho/r_i)$ adds one power to each radius. With $x=a_1+a_2$, $y=a_1-a_2$, $v=D-2N\log(d/2)$ the remaining radial density is proportional to $a_1 a_2 e^{-x}$ and
$$
 t=\cosh(y/N)-(1-s)e^{(x-v)/N}.
$$
A quick independent cutoff check uses $|y|\le x$. The upper bound on $t$ with $y=x$ decreases in $x$ because $(1-s)e^{-D/N}>1/2$. At $x=0,v\le0$ it is at most $s$, and at $x=T,v\le D$ it is strictly below $s$ by the second geometric test. Thus all omitted **feasible** points give nonpositive contributions.

## Angular construction and verifier logic

For the odd rows, spherical endpoint reproduction gives $K_j=C_j+C_{j-1}$, where $C_j$ has parameter $n/2$. In fact $H_j=C_j-C_{j-2}$ by differentiating the Gegenbauer generating series. The $K_j$ are orthogonal for $(1-t)d\mu$ by reproduction. Consequently $R=K_k+uK_{k-1}$ has real simple zeros. One direct proof uses interlacing to see alternating signs of $R$ at the zeros of $K_{k-1}$, with the two exterior zeros forced by the signs at infinity. At its largest zero $s$, $p=R/(t-s)$ has $p(s)>0$, and $F=Rp$ satisfies $[F]_0=(1+u)p(1)$. The final polynomial is $J=GF$.

For a03 the recurrence coefficients can be rederived by comparing the first two subleading monic coefficients of $P_j=C_j+(1-b)C_{j-1}$. These are $(1-b)j/(n+2j-2)$ and $-j(j-1)/(2(n+2j-2))$ for $j\ge1$, taking the second as zero for $j=1$. They give the stated $w_j,z_j$. The extra final shift is $u\ell_{k-1}/\ell_k=uk/(n+2k-2)$. At the left endpoint the leading minors yield exactly one negative pivot in $tI-A$, and at the right all pivots are positive. Thus even a completely inaccurate a06 Newton guess cannot pass the test for the wrong zero.

In [angles.py](../a06/angles.py), the three ratio tables implement $(n)_q/(n/2+1)_q$, $(n/2)_j/j!$ and $(n+2l)l!/(n(n)_l)$ respectively. The factor of two occurs exactly for unequal indices in the square. For an algebraic check on [the linearization proof](../a06/powers.md), use its final notation $a,b,c,Q,\lambda$. Multiply the proposed symmetry by $(\lambda+i)(\lambda+j)$ and subtract the swapped expression. With $E=(a-b)(\lambda-1)(c+1)(\lambda+c)$ the two numerator differences are $E(\lambda+Q+1)$ and $-E(2\lambda+Q)$ before the first is multiplied by $(2\lambda+Q)/(\lambda+Q+1)$. They cancel. The factored version there also covers a triangle index $-1$.

The downward parity sums are exactly $C_j=H_j+H_{j-2}+\cdots$. The base division uses
$$
 j[F]_{j-1}=(n+2j-2)([R^2]_j+s[F]_j)-(n+j-2)[F]_{j+1}.
$$
The positive degrees determine the quotient uniquely, and the zero-degree remainder vanishes because $R(s)=0$. In the Horner multiplication the first application to the zero vector adds a spare zero at the top. Truncating to $2k+\deg G$ entries retains **every** coefficient. The Taylor sign tests over subdivided intervals are sufficient by the triangle inequality. Setting the imported a03 cutoff on each call is sound in the supplied sequential verifier. A threaded variant would need to avoid mutable shared state.

### Independent angular check

I construct $j!C_j$ as an integer polynomial. Its coefficient of $t^{j-2h}$ is
$$
 (-1)^h\frac{j!}{2^h h!(j-2h)!}\prod_{r=0}^{j-h-1}(n+2r).
$$
The CSV decimals are parsed as exact fractions. Positive integer scalings of $R$ and $G$ cancel from the density quotient. I check the signs of $R$ at a new narrow bracket and positivity of all positive-order derivatives over it by a monomial translation. Taylor expansion at the upper end then precludes any larger root. For a03 and weighted the new bracket must also lie strictly within the supplied interval.

Synthetic division and ordinary polynomial multiplication give $J$. I check every harmonic projection directly, bypassing linearization and long division in the harmonic basis. For each $l$, let $b_m=\int t^mH_l(t)\,d\mu(t)$. Orthogonality and parity remove all degrees except $m=l,l+2,\ldots$. The first $b_l$ is positive by the positive leading coefficient. Rodrigues' formula and $l$ integrations by parts leave a positive constant times
$$
 \frac{m!}{(m-l)!}\int_{-1}^1 t^{m-l}(1-t^2)^{(n-3)/2+l}\,dt .
$$
Thus $b_m/b_{m-2}=m(m-1)/((m-l)(n+l+m-2))$ for $m\ge l+2$. Backward evaluation gives the projection divided by $b_l$. Its sign is the sign of $[J]_l$, and for $l=0$ it equals $[J]_0$ exactly. The final quotient uses $J(1)/[J]_0$ directly.

For $G,-G'$ the new test enlarges each interval to rational endpoints $A,B$ and checks $(1+x)^d P(A+(B-A)/(1+x))$ on the nonnegative half-line, after clearing denominators. Nonnegative coefficients with positive constant and leading coefficients suffice, including both endpoints. Otherwise recursion substitutes $1+2x$ into the polynomial and its coefficient reversal. This covers $[1,\infty]$ and $[0,1]$ respectively. All these coefficients are exact integers.

## Local shape and radial certificate

The sign of $F=(t-s)p^2$ is compatible with replacing $GF$ by $G(s)F$ from above on the entire retained interval because $G$ is nonincreasing there. Outside it $G>0$ on $[-1,s]$. This argument needs no lower bound for $G$ above $s$ except the separately checked $G(1)>0$ for the diagonal.

For the local identities in [a03](../a03/README.md), start with $(1-t^2)C_k'=(n+k-1)C_{k-1}-ktC_k$ from the generating function. Adding the corresponding equation at $k-1$ and using the recurrence gives
$$
 (1-t^2)K_k'=(1+t)\big(-kK_k+(n+2k-1)C_{k-1}\big).
$$
Eliminating $(1+t)C_{k-1}$ by endpoint reproduction yields the displayed monic lowering identity for the odd branch. The even one follows from the first equation alone. The recurrence one degree down gives the raising identity. With $f=q_k+a q_{k-1}$ the Jacobi differential operators differ by $d$ in the eigenvalue, so the mixture has source $+ad q_{k-1}$. On substitution at $s$, the source and its first two derivatives divided by $f'(s)$ are $eA,eX,e(BX/A-\lambda+d)$. Dividing the resulting derivative equations by $2A,3A,4A$ gives precisely the three formulas coded in a03.

My checker instead reads the translated coefficients $T_i=[x^i]R(s+x)$. With $(a,b,d)=(T_2,T_3,T_4)/T_1$ locally in this paragraph, the normalized $p(s+x)$ begins $1+ax+bx^2+dx^3$. Its logarithm gives $V=a^2-2b$, $W=a^3-3ab+3d$. For the odd witnesses the log slope of the weighted square is $L=2a-(n-3)s/(1-s^2)$.

The following points matter for the uniform sign.

1. For a negative increment $-z$, factor off $(1-x)^2e^{2x}$ for each $x=z/(s-r)$ where $p(r)=0$. Its Taylor coefficients from degree four on are nonnegative, so the deficit is at most $x^2+2x^3/3$. For the remaining weight and exponential the log has initial slope $-L$ and second derivative bounded below by $-(n-3)(1+s^2)/(1-s^2)^2$ for the odd branch. Adding deficits is valid even if the resulting lower bound is negative. This step avoids taking a log across another zero.
2. For a positive increment the cubic upper bound on $2\log(1+x)$ and the increasingly negative weight curvature give $\log\psi(s+z)\le Lz-J_0 z^2$, where $J_0$ denotes a03's scalar $J$. The exponential remainder is at most $e^{LcD}z^2\max(L,J_0cD)^2/2$ by $0\le z\le cD$ and $J_0,L>0$. This recovers $P$ with the required sign.
3. Put $c=(1-s)/N$, $g=(t-s)/c$, $f_{\pm}=(\pm(v-x))_+$ and $Z=f_-+Cf_-^2$. The lower bound on $g$ follows by bounding the exponential series from degree two by its first term times $(1-T/(3N))^{-1}$ for $x\ge v$. For $x<v$, use $1-e^{-u}\ge u-u^2/2$. For the upper bound the exponential's second derivative is at least $e^{-D/N}$ and the cosh second derivative at most $\cosh(T/N)$. In particular $g\le v-x+Qx^2\le D$ by $QT<1$. The geometric checks then retain the whole triangle, with $0<t<1$.
4. The negative part of $g$ is at most $Z$. Its positive part lies between $(1-D/(2N))f_+$ and $f_++Qy^2$. Thus the excess in $g^2$ over $(v-x)^2$ is at most $Z^2-f_-^2+2Qy^2 f_++Q^2 y^4$. Multiplying the lower bound for $\psi$ by a negative $g$ reverses the inequality, giving positive cubic and quartic costs. The positive-side saving has a negative sign, so replacing $f_+^3$ by its lower tangent at $D$ is safe, including where the tangent itself becomes negative. All residual nonlinear terms are convex in $v$, using the checked $S>0$. Hence two endpoint evaluations suffice for all separations.
5. The conditional density of $a_1/x$ is $6u(1-u)$, giving $\mathbb E[y^2\mid x]=x^2/5$ and $\mathbb E[y^4\mid x]=3x^4/35$. In a03 the array of nine moments suffices because $Z^4$ has degree eight. The shifted Horner signs compute $(x-v)^j$ and the leading minus in `pos3` converts this to $(D-x)^3$ on $[0,D]$. The code takes the larger of the two interval estimates. Both must be strictly negative.

For the independent integration I assemble the conditional majorant as an ordinary polynomial $P_0(x)$ separately on $[0,D]$ and $[D,T]$ at each endpoint $v$. I solve $U-U'=x^3P_0$ by descending coefficients. The primitive is $-e^{-x}U(x)/6$. This bypasses both the incomplete gamma sums and the shifted moment bookkeeping. For the weighted predecessor the same procedure uses its original absolute-cube majorant. In that case the weaker root-factor deficit $3x^2/2$ follows by using $1+2x+2x^2$ for $e^{2x}$, and the positive side uses the log tangent and $LcD<2T/N$.

Each decimal endpoint is checked by strict interval comparison. Newton steps, degree choices, LP searches and printed midpoint estimates never certify a sign. The result is a computer-assisted upper bound with a second implementation of the arithmetic checks.
