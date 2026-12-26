# Ratio 2.033 with the wider contour

[The audit](audit.md) finds no gap in the [radial Laplace proof](../../a37/improve/README.md) at $m\ge10^{12}$. Here is a separate extension. The same two-sided packet with constant $60M$ holds at $m\ge5\cdot10^{10}$. It gives the following lower bounds on
$$
 -\frac{\log_2\Delta_n}{n}-\frac12\log_2(2\pi/e)
$$
for unrestricted packing density $\Delta_n$ and every integer dimension $n=2m$ from the indicated endpoint onward. All gains in the table are in units of $10^{-6}$.

| Minimum $n$ | Displacement multiplier $A$ | Gain |
|---:|---:|---:|
| $10^{11}$ | 27 | .690105 |
| $2\cdot10^{11}$ | 21 | 1.191780 |
| $4\cdot10^{11}$ | 16 | 1.526705 |
| $10^{12}$ | 11 | 1.804308 |
| $2\cdot10^{12}$ | 9 | 1.935738 |
| $4\cdot10^{12}$ | 7 | 2.023454 |
| $10^{13}$ | 5 | 2.096585 |
| $2\cdot10^{13}$ | 4 | 2.131399 |

Only the first four rows require extending the new packet below its original dimension threshold. For higher dimensions take the strongest applicable bound, including those from [a55's crossing theorem](../../a55/detour.md) with the new slope. All rows here use the orthogonal-group caps.

## Packet from $m=5\cdot10^{10}$

Use the full proof reviewed in [audit.md](audit.md) with the changes below. The independent scripts use $m_0=5\cdot10^{10}$ throughout except [cap.py](cap.py), which checks the original parameters at $10^{12}$. [grid.py](grid.py) checks their replacement here.

### Positivity

Use $d=1.999999$, $N=dm$ as in a37. For the 96 corrected factors take the independent rounding intervals $[c_j,c_j+1/(dm_0)]$. The real, curvature and angular inequalities (1) and (2) of [the positivity proof](../../a37/improve/positivity.md) hold unchanged by [positive.py](positive.py). In particular $430^2<N$ and the derivative argument still gives $NJ\ge-1$.

Restrict the cubic comparison to $|u|\le90/\sqrt N$. Since $(1-152\cdot90/\sqrt N)^{-3}<1.15$, the local third derivative is bounded by $(1.15/1.04)V$ and thus by $5600\min(\beta,\beta^{3/2})$. In terms of $v=\sqrt{N\beta}\,u$ we have
$$
 |N f(u)+v^2/2|\le\frac{5600}{6\sqrt N}\min(90v^2,|v|^3).
$$
Hence $|U|\le e^{-.2v^2}$ here. The real part is positive on $|v|\le8$ and above $.6$ on $|v|\le1$. The upper cost in $dv$ for $|v|\ge8$ still in this range is bounded by $e^{-.2\cdot64}/1.6<.001$. On $90\le |x|=|\sqrt N\,u|\le\sqrt N$ the original global bound $e^{-.0025x^2}$ yields a tail cost at most $\sqrt{500}\,e^{-.0025\cdot90^2}/(.0025\cdot90)<.001$. The last tail costs at most $2\sqrt{500N}\,2^{-.005N}/(.005N-1)<.001$ as before. Thus the normalized integral, the gamma minorant and the reciprocal integral retain their original bounds, including the Stirling error at $m_0$.

### Finite codes

Let $N'=2m+1$ and $\epsilon=6\cdot10^{-9}$. For the nine classical rows take $w=3000$ and use the Gegenbauer proof with
$$
 a=\tfrac12\big((1-u^2)^{-1/2}-1\big)+6\cdot10^{-8},
 \qquad t_0=a-3.01\cdot10^{-8}.
$$
The floor cost $(w+2)/N'$ is below the allotted difference. The spectral excess exceeds $4.7885\cdot10^{-8}$ and the entropy slack before the $\epsilon$ deduction exceeds $2.4835\cdot10^{-7}$. Also $1+\log(w/\epsilon)<m\epsilon$.

Keep all 35 other rows of [capvals.py](../../a37/improve/capvals.py) with their original errors and direct radius scale. Use $w=2500$ in [the Casimir grids](../../a26/three.md#2-edge-factors-by-compression). The change that allows this range is to retain the signs in each eigenvalue shift when bounding the edge products. Let $Z=[0,1/(2m_0+1)]$ and $A_i=a_i-wZ$, $B_i=b_i-Z$, using interval operations. For every lattice point one has $\lambda_i/N'\in A_i$ and $\mu_i/N'\in B_i$ since the $\lambda_i$ range over the last $w$ integers ending at $\lfloor a_iN'\rfloor$. With **one-based** indices and $r$ rows, the respective sets of interval enclosures for the scaled full and compressed Casimir eigenvalues are
$$
 \mathcal D=\{A_i-(i-1)Z,\ -1-A_i+(i+1)Z\}_{i=1}^r\cup\{-rZ\},\qquad
 \mathcal R=\{B_i-iZ,\ -1-B_i+(i+1)Z\}_{i=1}^r .
$$
Every separation in the cofactor formula is bounded directly from these intervals. The same enclosures work in both orientations of every edge, since both endpoints are in the grid. The sine trial then uses $2(1-5/w^2)\sum_i\sqrt{p_i^+p_i^-}$ with the enclosed residues. The row gaps all exceed three, each last row exceeds $5\cdot10^{-7}N'$ and $\mu_i\ge2\mu_{i+1}$. Thus the previous dimension proof applies. This gives minimum spectral excess above $4.9154\cdot10^{-7}$ and entropy slack before deducting $\epsilon$ above $1.5679\cdot10^{-8}$. The dimension and trace losses fit under $10^{80}(N')^3<e^{m\epsilon}$ starting at $m_0$.

### Fourier and transfer

[fourier.py](fourier.py) uses the enlarged rounding intervals on every line and on the tail. The [residual checks](transfer.py) and the uniform-center comparison in [the audit](audit.md#two-sided-packet) still hold. In particular $10^{12}m^5<e^{10^{-7}m}$ at and above $m_0$. These are all the changes needed for the $60M$ packet with the same off-circle allowance $1.48(1-\sigma)_+$.

## Detour at the new slope

Use the polygon, poles and weights of [the two-sided detour](../../lead/spectral/README.md) with
$$
 (Y_0,c,D_0)=(2.13758,.3124486,2.033),\qquad
 H=\cosh(\pi Y_0),\qquad b=1.072076\frac{\pi c}{2H^2}.
$$
Here $412<H<413$, $C_-(Y_0)>.31244865605$ and the straight-bank ratio exceeds $2.03300795839$. We have
$$
 3.092114278439\cdot10^{-6}<b<3.092114278440\cdot10^{-6}.
$$
[edges.py](edges.py) verifies the changed constants. The following substitutions account for both sides of the slit.

The polygon in the $a$ coordinate is unchanged. The inequalities (1) and (3) in the detour proof involve only its rational data and $\pi$, so [a55's polygon test](../../a55/detour.py) still applies. In particular $Y_0\le Y<2.4$, $|u|<.04$, $Y-Y_0\ge.31|u|$. For $\xi=e^{i\pi W}$ use $|\xi|\le T_*=.001213$. The argument of $Z(W)$ has the same positive change from its midline value as before since $.05u^2$ dominates the new loss $.013u^2$. The midline ratio derivative still exceeds one since
$$
 (1-\pi(2Y_0^2+1/2)T_*)(1+1/(4\cdot2.42^2))>1.
$$
The logarithmic derivative of the modulus with respect to $u$ lies in $[0,.208]$. For the lower bound the rational term is at least $(2.4^2+.54^2)^{-1}$ and $2\pi T_* /(1-T_*^2)$ dominates the magnitude of the negative remainder. For the upper bound use $(Y_0^2+.25)^{-1}<.208$. Thus $.99<\sigma<1.01$ and $1.48(1-\sigma)_+\le1.48\cdot.208|u|<.31|u|$ for $u\ne0$, giving the required packet condition. At $u=0$ it follows by the midline inequality.

In the cost estimate replace $.008$ by $.009$ in the bound on $|E''|$. Use the full remainder for $-\log(1-\xi)-\xi$, as in [a55's check](../../a55/detour.py) and the correction at c8cd811. Its second derivative is bounded by
$$
 \pi^2\sum_{k\ge2} kT_*^k =
 \pi^2T_*^2(2-T_*)/(1-T_*)^2
 \le 2\pi^2T_*^2/(1-T_*)^2 .
$$
The resulting full curvature bound is below $.008576196$. In evaluating the last derivative remainder, $|W|\le\sqrt{2.4^2+.54^2}$ gives $(3+2T_*^2)|W|<7.5$. The change-of-modulus bound is now $|\sigma-1|/|z-i|\le .46|u|$, hence the quadratic loss in (2) of the detour proof is bounded by $.111u^2$. Since $.111H/(c(\pi\cdot.99999)^2)<16.8$, the polygon test still pays this full loss. Also $2(\sigma-\Im z)<1$. These bounds cover the detours including subtraction of the diagonal.

The extension to the left will have width below $.000084$. For heights at most $1.5$ use $|v|\le56/412$ and $|a|>7$ in the notation of the detour. Higher up use $|\tan(\pi\Re w)|<.001$ on this extension as in the earlier wide proof. These give $|U|<.0012$ and $\Re U\le0$ to the left. For the derivative bounds use $\cosh(1.5\pi)<55.67$ and $e=(55.67/412)^2$ in the ratio estimate $(1+1.25 e)/(1-e)^{5/2}$, giving the original $60b,3b$ bounds. Through absolute height $1.95$ on the central derivative disks one now has $|v|<.56$, yielding $|a|>1$, which suffices for every pole distance there. Thus the changed height preserves all the derivative bounds on $U$.

## Wider contour and density

Apply [the wider proof](../lower/README.md) with $3\le A\le27$, $d=Ab$, $\tau=md^2\ge284$ and **linear coefficient $.009$** throughout. That is, use
$$
 h=U-.009b(w+d)-.88d^2\frac{w+d}{.88\sqrt d+w+d},
 \qquad \kappa=.009+A\sqrt d,
$$
$$
 \gamma=1-\kappa-\frac{2.4A^3b+16b+(2.41+\tfrac12\log\tau)/(mb^2)}{A-1},
 \qquad q_0=\frac2\pi(1-\gamma b).
$$
Again require $\gamma>0$. The finite weighted inequality in the wider proof holds with this $q_0$.

Here $d<.000084$ and $\kappa<.32$, the rational derivative estimates are unchanged, and the right-half bound $1.009+4(.88)^2 A d^{3/2}<1.01$ retains $|h'|\le1.01b$ on the real axis. The descent losses $327b$ and $.0013$ and both curvature bounds hold. For the left-edge cost use the endpoints $A=3,27$ in the convex large-height test. The finer estimates through height $.025$ use the same local constants, and the bound on $F(s_0)$ and the expression for the exponent $C$ remain unchanged with the new $\kappa,\gamma$.

On the right use the already proved $|Z''|\le3.5$ within $.05$ of 1 in computing the cutoff. This gives
$$
 p-x_*\le\left(.55\cdot1.4^2+\frac{1.01}{\pi/2-3.5\cdot1.4\sqrt b}\right)b<1.76b .
$$
The dual excess is then at most $3.49b^{3/2}$. The increased linear coefficient gives $.009/\sqrt b>3.49+1.5$ and $.46\cdot.009/\sqrt b>1.5$. Thus the right and detour costs fit the same $.001d e^{mC}$ allowance by $C\ge-27b^2$. All other estimates in the low kernel and pole argument persist with $1.4\sqrt b>.0021$. The resulting comparison $11e^{-2.41}<.99$ and strict normalized gap give the finite inequality. The envelope input is unchanged.

Finally the gain above the base exponent is at least
$$
 \frac{-\log(1-\gamma b)+\log(2\pi m)/(2m)}{2\log 2}.
$$
The derivative lower bound in [the wider proof](../lower/README.md#passage-to-density-and-endpoint-checks) still applies with $b(A-1)<.000084$ and $284/(3b)^2<6.2\cdot10^{12}$. The gains therefore hold from the stated endpoints on. The script checks both sides of every rounding interval. For comparison, without enlarging the detour displacement, the a55 crossing estimate with the new slope gives a gain above $1.1705455\cdot10^{-6}$ at $n=2\cdot10^{12}$.

## Replay

Run from the root with NumPy installed. The scripts use integer intervals with outward rounding in units $10^{-40}$ as in [the product review](../product/README.md). Only the choice of candidate widths uses floating point. The analytic proofs are independent of this choice and are not formally verified.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for check in cap grid positive fourier transfer edges
do
  taskset -c 15 venv/bin/python -B sprint/a52/new/$check.py || exit 1
done
~~~

See [the scalar and gain checks](checks.log), [the positivity replay](positive.log), and [the vertical bounds](fourier.log). For the underlying wider contour and envelope see also [a55's independent review](../../a55/wide/README.md).

As an optional cross-check, [arb_check.py](arb_check.py) reruns the source Arb code with independently enlarged rounding intervals of width $1.002\cdot10^{-11}$. With python-flint installed use the same command with the script name arb_check.py. This test passes on 84 real, 292 curvature and 11001 angular cells.
