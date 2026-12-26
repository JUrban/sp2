# Four-pair application

Apply [the four-pair detour proof from $m=10^{12}$](../../a55/detour.md) with the packet estimate in [README.md](README.md), retaining the four triples and polygon. With the crossing theorem and polynomial envelope used there, the unrestricted density satisfies
$$
 -\frac{\log_2\Delta_n}n\ \ge\ \frac12\log_2(2\pi/e)+\frac{(1-\eta)b}{2\log 2},\qquad n=2m\ge2\cdot10^{12},
$$
where
$$
 Y_0=2.13758,\qquad c=.3124486,\qquad A=\cosh(\pi Y_0),\qquad b=1.072076\frac{\pi c}{2A^2},
$$
$$
 \tau=mb^2,\qquad \eta=3.65\sqrt b+112b+\frac{3.35+\tfrac12\log\tau}{\tau}.
$$
The added term increases with dimension. The following rounded-down bounds use [gain.py](gain.py).

| Minimum $n$ | Gain in units of $10^{-6}$ |
|---:|---:|
| $2\cdot10^{12}$ | 1.17054 |
| $4\cdot10^{12}$ | 1.65254 |
| $2\cdot10^{13}$ | 2.08405 |
| $2\cdot10^{14}$ | 2.19958 |
| $2\cdot10^{15}$ | 2.21354 |
| $2\cdot10^{16}$ | 2.21518 |

Here are the changes in the estimates of the [detour proof](../../lead/spectral/README.md). The geometry (1), the pole distances and the fitting check (3) are independent of the height and remain unchanged. The updated height gives $A\in(412,413)$, $c<C_-(Y_0)$ and midline ratio exceeding $2.03300795$. On the extension through height $1.5$, use $|v|\le55.67/412$ and $|a|>7$. This suffices for the pole distances. The same derivative comparison with $e=(55.67/412)^2$ gives $|U'|\le60 b$ to height $1.5$ and $3b$ to height $.51$. The supremum estimate is $|U|<.001$, so the other local and large-height estimates persist. Also $Y_0>1.95$.

On the detour $Y_0\le Y<2.4$, take $T=.001213$ as the upper bound for $e^{-\pi Y}$. In the packet ratio estimate, the $u^2$ coefficient from the phase correction is below $.013$, while the positive term still exceeds $.05$. The midline derivative remains greater than one there by the same calculation with this $T$ at $Y_0$. Thus the ratio increases by at least $.31|u|$ on the polygon. For the modulus derivative use $(Y_0^2+1/4)^{-1}<.208$. In particular $.99<\sigma<1.01$ and $1.48(1-\sigma)_+\le1.48\cdot.208|u|<.31|u|$ for $u\ne0$. The curvature and modulus bounds become $|E''|<.009$ and $|\sigma-1|/|z-i|\le .46|u|$. Consequently the loss in (2) is at most $.111u^2$. The fitting check is sufficient because $.111A/(c(\pi\cdot.99999)^2)<16.8$. All these scalar substitutions are verified by the directed calculation.

The normalized gap is above $.6366$, $1.36\cdot10^{-6}<b<7\cdot10^{-6}$ and $\tau>4.45$. The operator bound at $M=1$ contributes $60+1<m^2$ after diagonal subtraction, and all crossing estimates now apply as in the four-pair proof. This application uses only the $1.48$ version of the packet slope.
