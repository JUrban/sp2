# Finite constants after the angular correction

Using [Astra 15's finite contour theorem](../a15/slit.md), the [angular estimate](angle.md) gives, for integer $n\ge6\cdot10^{28}$,
$$
 -\frac{\log_2\Delta_n}{n}\ge\frac12\log_2(2\pi/e)+1.66145\cdot10^{-11}. \tag{1}
$$
This takes $Y_0=4.00857$ and $c=.31825$. With $c=.318$ and the same $Y_0$, the gain is above $1.6601\cdot10^{-11}$. The latter choice uses the original constants of Astra 15 throughout the contour argument. Both versions improve the bound on finite weighted Gaussian quadratic forms there. This is a mathematical proof with directed scalar checks, subject to the cited finite contour and spherical-code inputs.

## Packet constants

The [angular proof](angle.md) gives a packet threshold $D\ge3.94631$ for $q\ge .6366195$ and $m\ge10^{24}$ with exactly these changes:

* Use $\kappa=1.1179883$, retaining $\alpha=.1168$, $\beta=.0575$, $h=.0073$ and the short-part bound for $C>.92$ from [packets.md](packets.md). The latter uses only $q\ge .6366$.
* For the long part, use the spherical estimate at $c=\max(0,1-.31830975/L)$. The adaptive mesh in [finite.py](finite.py) covers $[.085,4]$ with 4170 intervals $[l,L]$ satisfying $B(L)<\kappa l-.094012$. The tail after 4 satisfies the same estimate with the factor $2M$ as in [packets.md](packets.md). Since $c\le.93$ throughout, [Astra 15's finite radial bound](../a15/radial.md) applies, giving a total row cost at most
$$
 M(4170+2)e^{-(.094012-10^{-7})m}\le M e^{-.094011 m}.
$$
* At $D=3.94631$ we have $C>C_0$ and $\log(t\ell/(t'\ell'-h^2))<.094010$. Up to $3.96$ the same derivative estimate as in [angle.md](angle.md) gives a strictly negative exponent in the last step. The small-residual bound and all conditions on $t',\ell',h$ are checked with the new constants. Above $3.96$ use [packets.md](packets.md) and [the finite radial bound](../a15/radial.md) as before.

These changes yield $|z-i|^m |1+f(z)|\le3$ for the jointly normalized extremal finite set and unit weights of the finite contour argument. In fact $M=1$ there.

## Substitution in the slit theorem

The normalized gap to exclude is $q\ge q_0=p(1-(1-100\sqrt b)b)$ with $p=2/\pi$, $b=\pi c/(2\cosh^2(\pi Y_0))$. For both values of $c$, $p(1-b)>.6366195$. By [the midline formula](../a14/slit.md#the-unit-circle), at $Y\ge Y_0$ the packet ratio is $x-1/(4x)$, where $x=(Y+t/2)/(1-2Yt)$, $t=e^{-\pi Y}$. The derivative of $x$ has numerator
$$
 (1-\pi t/2)(1-2Yt)-2(\pi Y-1)t(Y+t/2)>.99-.01>0.
$$
For the first term use monotonicity of $Yt$ and $t$, and for the second use monotonicity of $(\pi Y-1)Yt$ and $(\pi Y-1)t^2$, with the checks at $Y_0$. Thus $x-1/(4x)\ge x(Y_0)-1/(4x(Y_0))>3.94631$.

The $c=.318$ choice now applies directly in [Astra 15](../a15/slit.md), which permits any $Y_0\ge3.7$ subject to its packet and size conditions. To increase $c$ to $.31825$ replace the bank estimate by [Astra 14's sharper inequality](../a14/optimal.md),
$$
 (\log|Z(1/2+iY)-i|-\Re D(1/2+iY))\cosh(\pi Y)
 \ge 1/\pi-1.025Y_0^2 e^{-\pi Y_0}>.31825 .
$$
It still dominates $\Re U=c/\cosh(\pi Y)$ on the cuts. All remaining contour bounds on $U$ use only $A=\cosh(\pi Y_0)>54000$, $|U|\le c/A<6\cdot10^{-6}$ and the displayed derivative formula in terms of $b<2\cdot10^{-10}$. In particular both the endpoint estimates of [Astra 12](../a12/slit.md) and the Cauchy estimates on the central rectangle in [Astra 15](../a15/slit.md) hold unchanged.

For $m=n/2\ge3\cdot10^{28}$ we have $m b^{5/2}\ge\log m$ by monotonicity of $m/\log m$ and evaluation at the endpoint. Therefore the finite contour theorem gives the normalized gap exclusion, and the density formula there gives a gain of at least $(1-100\sqrt b)b/(2\log 2)$, proving (1).

## Replay

The finite version uses [check.py](check.py) and [finite.py](finite.py) for the packet estimates and parameter substitutions. It does not need the intermediate [angle.py](angle.py). With the other cited finite checks the replay from the repository root is

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for proof in a04/check a04/finite a12/check a14/slit_check a15/check
do
  taskset -c 0 venv/bin/python "sprint/$proof.py" || exit 1
done
```
