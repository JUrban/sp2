# Combining the one-row spherical bound with correlated corners

For every integer $n\ge2\cdot10^{24}$ we obtain the unrestricted packing bound
$$
 -\frac{\log_2\Delta_n}n\ge \tfrac12\log_2(2\pi/e)+2.5034\cdot10^{-11}.
$$
For $n\ge10^{27}$ replace the last term by $2.5453\cdot10^{-11}$. Use the [correlated five-point proof](correlate.md), the [one-row cap argument](../a26/README.md#4-one-row-cap-estimate) based on [Astra 23](../a23/path.md#finite-path-inequality), and [the localized slit theorem](../lead/exponent/finite.md). All new finite scalar comparisons use [one_row.py](one_row.py) with [replay output](one_row.log).

## Shell rate

In the radial count of the correlated proof let $q\ge .6366197$, $m\ge10^{24}$ and $N=2m+1$. The hemisphere lift gives cosine $s=1-.31830985/L$ at squared radius $L$. In the range $.54\le L\le1.01$ use
$$
 \gamma=.005,\quad G=\gamma(1+\gamma),\quad y=s+2\cdot10^{-7},\quad
 Q=\frac{8G+y^2+y\sqrt{16G+y^2+64G^2}}{8(1-y^2)},\qquad
 \alpha=(\sqrt{1+4Q}-1)/2.
$$
This choice solves $2(Q-G)/\sqrt{Q(1+4Q)}=y$. The count of points is at most
$$
 \exp\big(m[2H(\alpha)-2H(\gamma)+10^{-9}]\big),
 \qquad H(u)=(1+u)\log(1+u)-u\log u. \tag{1}
$$
We only need (1) at upper endpoints in the finite mesh.

Indeed, use the proof of (10) in [Astra 26](../a26/README.md#4-one-row-cap-estimate), replacing $a_0$ there by $\alpha$ and $b_0$ by $\gamma$. The interval consists of the last $10^4$ consecutive degrees ending at $\lfloor\alpha N\rfloor$, with rank degree $J=\lfloor\gamma N\rfloor$. For $Q_i=(i+1)(i+N-2)$ on an edge, $Q_-= (\alpha-10^{-15})(1+\alpha-10^{-15})\le Q_i/N^2\le Q$. Also $J(J+N-3)/N^2\le G$. The [interval checks](one_row.py) at every tested endpoint give $.04<\alpha<.25$ and
$$
 (1-5\cdot10^{-8})\frac{2(Q_--G)}{\sqrt{Q(1+2\alpha)^2}}>s+5\cdot10^{-8}.
$$
Thus the same sine trial vector works, as $\cos(\pi/10001)>1-5\cdot10^{-8}$. The trace estimate and dimension bounds there apply without any further change. In particular $10^{20}N^2\exp(2m(H(\alpha)-H(\gamma)))$ is an upper bound and $\log(10^{20}N^2)<10^{-9}m$. This proves (1).

## Packet constants

Apply [the correlated five-point proof](correlate.md) for $3.87737\le D\le3.891$ with
$$
 \rho=.364,\quad f_0=1/(1+\rho),\quad
 C>.90486,\quad \beta>1.445196,\quad \beta/h^2<1.4421321.
$$
Use $.65$ for the short threshold throughout, and $.9306$ for the lowered $C$ in the $J\ge.51$ tail. The factor $10^6$ in the probability argument still suffices since $.0007(1.44)^2>400\cdot10^{-6}$. The path matrix and scalar comparisons are verified on 52 intervals covering this $D$ range.

For the shell checks take the minimum of the old rate $B(L)$ with the bracket in (1) wherever the latter is used. A common error $10^{-7}$ suffices by [the finite classical estimate](../a15/radial.md) and (1). The short and long covers in the [replay](one_row.log) use 7 and 4462 intervals with margins $.00005$ and $.0000015$ respectively, so the exponential rate $.000001$ in the second radial estimate still holds. All other steps of the correlated proof are unchanged. For $D\ge3.891$ use the [original five-point proof](duplicate.md#explicit-finite-result), which requires only $q\ge.6366$.

## Contour constants

Set $Y_0=3.940677$ and $c=.318243$. The packet ratio $x(Y)-1/(4x(Y))$ at $Y=Y_0$ exceeds $3.87737$ and increases thereafter by the [five-point proof](duplicate.md#interval-verification-and-transfer). Also $1/\pi-1.025Y_0^2 e^{-\pi Y_0}>c$, so the bank estimate follows from the [sharper slit inequality](optimal.md). Thus $\Re U$ on the banks is dominated by the available margin of the normalized packet estimate. In particular the linear penalty on the banks is fully retained. The other estimates for the tilt in the [effective contour proof](../a15/slit.md) and [the endpoint estimates](../a12/slit.md) still hold since $A>54000$, $b=\pi c/(2A^2)<2\cdot10^{-10}$, $|U|\le c/A<6\cdot10^{-6}$ and the same derivative formula holds.

The [localized contour theorem](../lead/exponent/finite.md) now applies. In its notation $p(1-b)>.6366197$, $\sqrt b<6\cdot10^{-6}$, $\tau=mb^2>1246$, $mb^{3/2}>2\cdot10^8$, $20462 b<\sqrt b$ and
$$
 71\sqrt b<\eta=71\sqrt b+(17+\tfrac12\log\tau)/\tau<.017 .
$$
These satisfy the derivative and Taylor requirements there. The lower bounds on $\tau$, $mb^{3/2}$ and $W(s)$ improve. The dyadic transfer in the finite five-point proof gives the required $m^2$ packet estimate at the resulting gap. As $\eta$ decreases with dimension, the directed evaluation of $(1-\eta)b/(2\log 2)$ at $m=10^{24}$ and $5\cdot10^{26}$ gives the two asserted gains.
