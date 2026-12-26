# Four-pair detour through dimension $2\cdot10^{12}$

For all integers $n=2m\ge 2\cdot10^{12}$, combine [the symmetric detour](../lead/spectral/README.md) with the [finite product proof](product.md) and [improved crossing theorem](crossing.md). For either row use
$$
 b=1.072076\frac{\pi c}{2\cosh^2(\pi Y_0)},\quad
 \tau=mb^2,\quad \eta=3.65\sqrt b+112b+\frac{3.35+\tfrac12\log\tau}{\tau},
 \quad q_0=\frac2\pi(1-(1-\eta)b).
$$

| Packet | $Y_0$ | $c$ | Ratio |
|---|---:|---:|---:|
| Two additional caps | 2.17363 | .3129091 | 2.070 |
| Classical only | 2.18727 | .3130743 | 2.084 |

The finite Gaussian operator estimate in [product.md](product.md) holds at this $q_0$, and the unrestricted density satisfies
$$
 -\frac{\log_2\Delta_n}{n}\ge
 \frac12\log_2(2\pi/e)+\frac{(1-\eta)b}{2\log 2}.
$$
The last summand increases with $n$. The following lower bounds, in units of $10^{-6}$, apply for all dimensions from the indicated endpoint onward.

| Minimum $n$ | Two additional caps | Classical only |
|---:|---:|---:|
| $2\cdot10^{12}$ | .52751 | .30000 |
| $4\cdot10^{12}$ | 1.09828 | .90797 |
| $2\cdot10^{13}$ | 1.61239 | 1.45695 |
| $2\cdot10^{14}$ | 1.75115 | 1.60560 |
| $2\cdot10^{15}$ | 1.76805 | 1.62377 |
| $2\cdot10^{16}$ | 1.77005 | 1.62591 |
| $2\cdot10^{20}$ | 1.77031 | 1.62619 |

## Transfer and arithmetic review

The [two-sided packet argument](../lead/spectral/packet.md) only uses the product density through its reciprocal integral, the short and long Fourier estimates, the finite caps and their polynomial costs. All these estimates hold with exactly the same constants from $m=10^{12}$ by [product.md](product.md). Indeed the comparison there uses $\kappa\ge\kappa_0$ and $\kappa/h\le\kappa_0/h_0$, so one can majorize the entire radial sum by the one at the threshold before any cap integration. The extra Gram width $\gamma$ and overlap correction $\delta$ are nonnegative by the same algebra for $D\ge D_0+1.53(1-\sigma)_+$. Thus $[2(\sigma-\Im z)]^{m/2}\|A_z\|\le10^4M$ throughout the required domain. This uses the product variant alone.

Use the four exact triples and polygon of the symmetric detour note at `96f6341`. I checked the geometry, packet cost and transfer. One correction concerns the small left extension. At a real negative point $\zeta^2$ is positive, so the high-edge proof there needs a height split. At $|\Im w|\le1.5$ use $|v|\le56/461$ and $|a|\ge\sqrt{(461/56)^2-1}>8$. At greater heights $|\tan(\pi\Re w)|<.00005<\tanh(\pi|\Im w|)$ gives $\Re\zeta^2\le0$, so $|\Im a|\ge1$ by $a^2=\zeta^2-1$. This proves the pole distances on that extension. The [updated proof](../lead/spectral/README.md#tilt-and-domain) includes this correction.

[detour.py](detour.py) repeats the polygon checks with integer intervals. It bisects each segment, encloses $V,X$ by their endpoint ranges, and uses $X/V=.72$ on the first segment. There are 679 accepted cells. This checks (1) and (3) of the detour note, including the pole distances, and the script also checks the scalar estimates in (2). In the modulus estimate the upper bounds for $|E''|$ and $|\sigma-1|/(|z-i|\cdot |u|)$ are $.007696$ and $.450914$ respectively. For the detour lengths one has $|a|<.6$ and $|\tan(\pi w)|\le\coth(2\pi)$.

Both slopes remain in the crossing range. In fact $b>2.4690158\cdot10^{-6}$ or $b>2.2674253\cdot10^{-6}$, respectively. All the local derivative bounds, real-axis signs, and large-height tilt bounds used in [crossing.md](crossing.md) follow from [the detour transfer](../lead/spectral/README.md#transfer-through-the-effective-crossing-argument). The lower heights through $1.9$ stay clear of both detours. The reconstruction pole stays more than one unit away from them. The displacement, minimum, cutoff and kernel estimates depend on $U$ only through those retained bounds.

With the linear coefficient now $1.25\sqrt b$, the four new detours have $|H/\mathcal W|\le m^2e^{-.57m b^{3/2}}$, since $.46\cdot1.25>.57$ and the rational term has nonpositive real part. On the retained banks the exponent coefficient is $.625$. Using the contour lengths from the transfer, these integrals and the high energies and subtracted term together cost at most $.001b e^{mC}$ by
$$
 10m^2 e^{-m(.04-1.44\sqrt b)b^{3/2}}<.001b,
$$
verified from $m b^{3/2}=m^{1/4}\tau^{3/4}$, $m\ge10^{12}$ and $\tau\ge4.45$. This covers the sole change to the reconstructed contour cost. All remaining estimates of the improved crossing proof follow verbatim.

From the repository root run the [product replay](product.md#replay) and

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 16 venv/bin/python -B sprint/a55/detour.py
```
