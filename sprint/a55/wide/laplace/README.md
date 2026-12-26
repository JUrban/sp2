# Radial Laplace packet at ratio 2.034 from $m=2\cdot10^9$

Under the hypotheses of [a37's radial Laplace packet](../../../a37/improve/README.md), for $n=2m\ge4\cdot10^9$ and $.99\le\sigma\le1.01$,
$$
 D\ge 2.034+1.48(1-\sigma)_+
 \quad\Longrightarrow\quad
 [2(\sigma-\Im z)]^{m/2}\|A_z\|_{2\to2}\le60M.
$$

Keep the design parameter $D_0=2.033$ and all 96 factors of a37. The extra $.001$ in the hypothesis gives a strict decrease of the residual Gaussian weight, enough to cover the larger cap errors needed here. We specify changes to [the audited proof](../../../a52/new/README.md) with its [numerical audit](../../../a52/new/audit.md).

## Positive transform

Use the notation of [the positivity proof](../../../a37/improve/positivity.md), with $d=1.999999$, $N=dm$. The script [packet_check.py](packet_check.py) calls the original a37 real-axis and angular verifiers with enlarged rounding enclosures $c_j+[0,2.502\cdot10^{-10}]$. The derivative argument at $1/2$ still applies since $430^2<N$.

For $|u|\le70/\sqrt N<.00112$, improve the cubic comparison by enclosing each root derivative separately. With $p_j=r/(r-a_j-i b_j)$ we have
$$
 |f'''(u)|\le
 2+4\sum_j\nu_j\left(\frac{|p_j|}{1-.00112 |p_j|}\right)^3
 <1100\min(\beta,\beta^{3/2}),\qquad .04<\beta<500.
$$
The first bound follows from the same logarithmic derivatives. For the other bounds the script bisects $x=r/(1+r)\in[0,1]$ using the real rational expressions
$$
 |p_j|^2=\frac{x^2}{q},\quad
 \Re(p_j^2)=\frac{x^2((x-a_j(1-x))^2-b_j^2(1-x)^2)}{q^2},\quad
 q=(x-a_j(1-x))^2+b_j^2(1-x)^2.
$$
It checks 320 cells including the bound $|p_j|<152$. Thus, with $v=\sqrt{N\beta}\,u$,
$$
 |N f(u)+v^2/2|\le\frac{1100}{6\sqrt N}\min(70 v^2,|v|^3).
$$
Hence $|U|\le e^{-.29v^2}$ here, the real part is positive on $|v|\le8$ and above $.6$ on $|v|\le1$. These intervals lie inside the central comparison since $70\sqrt\beta>14$. The cost from $|v|\ge8$ still in this range is below $.001$. With $x=\sqrt N u$ the range $70\le |x|\le\sqrt N$ costs at most $\sqrt{500}e^{-.0025\cdot70^2}/(.0025\cdot70)<.001$, and the outer power tail still costs below $.001$. The original normalized integral bound $.008/\sqrt N$ therefore holds, as do the gamma minorant and the reciprocal integral bound $10^6$ by the same Stirling estimates.

## Fourier lines and caps

Increase all 14 vertical-line bounds $B$ of a37 by $10^{-6}$. The a37 vertical checks with the enlarged rounding intervals now pass, and the $.28$ tail bound holds as before. These checks are in [packet_check.py](packet_check.py). Thus the original Fourier inequalities (2) and (3) hold with this change in (2). All 44 cap errors $e$ can be increased uniformly by $.00004$ in the finite code estimates. At the smallest radius $.3184$ the direct bound becomes $e^{.00005m}$. The short comparisons still have exponent below $-.001+.000041<-.0009$.

Here are the changes in [caps_check.py](caps_check.py) from a52. Put $N'=2m+1$ and $\epsilon=1.5\cdot10^{-7}$. In the nine classical rows take $w=1500$ and use
$$
 a=((1-u^2)^{-1/2}-1)/2+9\cdot10^{-7},
 \qquad t_0=a-3.76\cdot10^{-7}.
$$
The floor loss $(w+2)/N'$ is below the allotted difference. The script checks the spectral and entropy inequalities at the increased errors, both including $\epsilon$, and $1+\log(w/\epsilon)<m\epsilon$.

In the 35 other rows retain the same one-based interval shifts of [a52](../../../a52/new/README.md#finite-codes). Use $w=800$ and increase only $a_1$ by $i\cdot10^{-6}$ with an integer $0\le i\le7$. The script selects the first $i$ passing both directed inequalities with the new errors and calls the same signed interval checks of the grid, gaps, residue factors and spectral excess. The integers are in [caps_check.log](caps_check.log). The entropy bound includes $\epsilon$, and the original dimension prefactor $10^{80}(N')^3$ is below $e^{m\epsilon}$ starting at $m=2\cdot10^9$.

## Paying the costs with the residual

Apply the original long distance subdivision and $h_0,\kappa_0$ choices at $D_0=2.033$ of [a37](../../../a37/improve/README.md#long-intervals-and-residual-transfer), with the original $C=h_0-g_0$. For a lower endpoint $p\ge.45$ and at any center, (4) and its proof of (5) now give
$$
 e^{mW'}(\kappa_0/h_0)^m\!
 \sum_{|X_i-p'|^2\ge p(h_0/\kappa_0)^2}
 e^{-m\kappa_0|X_i-p'|^2}
 \le600m^2 e^{(-10^{-6}+.000041)m}.
$$
Indeed $W'$ is increased by at most $10^{-6}$ and each count by at most the factor $e^{.00004m}$. The same applies to the final $p=6$ tail.

For the actual parameters, $\gamma,\delta\ge0$, $L<.236$ and $\kappa/h\le\kappa_0/h_0$ still hold by the original proof. Moreover with $R_D=\sqrt{1+D^2}$ one has
$$
 4(\kappa-\kappa_0)=2(\sigma R_D-R_{D_0})-\sigma^2+1
 \ge2\cdot.99\cdot.897\cdot.001
$$
by first applying a37 at $D-.001$ and then using $R_D'\ge.897$. Thus the actual residual cutoff is at least $p(h_0/\kappa_0)^2\ge.45/4$ since $h_0\ge g_0$. The increased Gaussian exponent on each retained term pays at least
$$
 (\kappa-\kappa_0)\cdot.45/4>.000041 .
$$
This restores the original (5) with the actual parameters. All polynomial losses fit under $10^{12}m^5<e^{10^{-7}m}$ at and above this endpoint. The original two-sided shear argument therefore yields $60M$ throughout the stated range.

## Four-pair detour

In [a52's detour transfer](../../../a52/new/README.md#detour-at-the-new-slope) choose
$$
 Y_0=2.13855,\qquad c=.3124486,\qquad H=\cosh(\pi Y_0),\qquad
 b=1.072076\frac{\pi c}{2H^2}.
$$
The new lower bounds are $C_-(Y_0)>.31246151$ and midline ratio $>2.0340032$. We have $412<H<415$, $3.073326168293\cdot10^{-6}<b<3.073326168294\cdot10^{-6}$. The same polygon and all local bounds persist. In particular the checks for the upper height $2.4$, the midline derivative at least one, and $.111\cdot415/(c(\pi\cdot.99999)^2)<16.8$ are in the script. The other estimates persist by $H>412$, $e^{-\pi Y_0}<.001213$ and the increase of $Y_0$. In the modulus loss formula $\sqrt{Y_0^2+.25+u^2}/(Y_0^2+.25)$ decreases. The off-axis shift remains allowed by $1.48\cdot.208<.31$.

## Replay

From the repository root with python-flint run

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for f in packet_check caps_check
do
  taskset -c 13 venv/bin/python -B sprint/a55/wide/laplace/$f.py || exit 1
done
~~~
