# Independent review of the wider contour

I find the two gains at dimension $10^{11}$ and all fourteen subsequent entries of [a52/lower](../../a52/lower/README.md) at commit `8f45821` supported by the argument. This is a mathematical review and independent numerical verification. The scripts use Arb through python-flint. They do not formally verify the proof. I also ran the four supplied integer scripts successfully.

## Subsequent improvements

These use the same crossing identity and the same normalization as the audited argument. Write $\beta=\tfrac12\log_2(2\pi/e)$ and let $\Delta_n$ denote the unrestricted packing density. Each listed gain is a lower bound on $-\log_2(\Delta_n)/n-\beta$, valid from the indicated integer dimension onward.

| Minimum dimension | Gain | Proof |
|---:|---:|---|
| $4\cdot10^9$ | $8.867\cdot10^{-9}$ | [Polynomial window and signed central integral](disc/README.md) |
| $4.5\cdot10^9$ | $8.867\cdot10^{-9}$ | [Split primal mass on both rays](window/README.md) |
| $5\cdot10^9$ | $2.4386\cdot10^{-8}$ | [Signed connector integral](laplace/signed.md) |
| $5.4\cdot10^9$ through $2\cdot10^{13}$ | 19 gains from $1.7292\cdot10^{-8}$ to $2.154429\cdot10^{-6}$ | [Variable local displacement](laplace/contour.md) |
| $9\cdot10^9$ through $2\cdot10^{12}$ | 10 gains using only classical code bounds | [Second table](laplace/contour.md) |

The basic [local displacement construction](notch.md) uses an analytic correction, a short displaced contour segment, and a signed pole comparison. Its first version uses [two-sided product packets](reduced.md). The stronger versions use a [radial Laplace packet](laplace/README.md) and a [dual envelope](envelope.md) valid from $m=n/2=2\cdot10^9$. Each note gives its own replay instructions. See also the independent reviews of the [local construction](../../a59/notch/README.md) and [the gains from $4.5\cdot10^9$ upward](../../a59/window/README.md).

## Checks specific to this step

* The four-pair geometry is [the same](../detour.md) except for the left extension. Its additional width preserves the small-height $56$ bound and gives $|\tan(\pi s)|<.001$ at real parts in $[-d,0]$, enough for the large-height proof. Through height $1.95$ the extension is clear of the poles and cuts by $2\cosh(1.95\pi)<\cosh(\pi Y_0)$. For the new tilt one can write the rational part as $-Kd^2+K^2d^{5/2}/(K\sqrt d+z)$. The constant on each vertical and the monotone real part of its summand give exactly the sign required for every retained height. On the right half the extra second derivative costs less than $b$. On the left half the weaker bound $.0002$ fits the upper curvature slack $(2.5-T^2)/2$. The loss $327b$ in descent remains valid, including on $s<0$.
* For the left-edge estimate the third derivative of $J$ at heights up to $.025$ only needs an upper bound. Both terms omitted in a52 are nonpositive since $\Re Z',\Re Z'''>0$ there. For small $t$ the sign of the retained $-\gamma^2 b^2/2$ follows by exact expansion. In fact the two positive allowances $d^3/2$ and $\gamma bd$ after expansion leave additional slack $d^4/(2(1+d))+\gamma^2 b^2d/2$. For the two endpoints $A=3,34$ the large-height inequality has slack above $.02007,.04918$, respectively. Its left side after moving $-1/A$ over is convex in $A$. The rational term covers the small-height loss by the quadratic maximum used there. The lower bound on $F(s_0)$ uses the first derivative bound integrated on the real interval of length $s_0+d$, which is nonnegative. This yields exactly the linear coefficient $1-\kappa$.
* The low-energy integral on the original right edge is absolutely integrable before deforming any contour because the measure is finite on compact energy intervals. In the two branches of the local Taylor calculation our bounds on the scaled integrated error are $.139897,.097100$. For $s\le.001$ the improved curvature uses $Z''(s)\ge0$ for $s\ge0$ and $0\le x\le2.02 b$ for negative $s$. Both stated kernel floors follow. At the pole shift, replacing $31$ by $1.5$ uses $2.5(1+d)+280(.001+\delta)<3$. For the undisplaced line as well as a displaced one, $|s'-u|\ge\delta$, giving the elementary integrable majorant used in (7). Its central cost is at most $.912192$. The minimum retained exponent on the rest of the central vertical is $.298\cdot10^{-6}mv$. The lines stay within the strip, and an atom at $s=u$ uses the line to the right, with no residue. In the residue case $s<u$ gives $Z(s)\le Z(u)$. These facts justify the joint coefficient $5.25$. Completing the square for $E$ takes the loss $1/(1.8\tau)$ because $s_0<0$. The term $3.02$ includes division by $W(u)$ and the bound on $E(u)$.
* The telescoping expression for the exponent after subtraction is $(1-\kappa-\gamma)(A-(1-\kappa+\gamma)/2)$. The factor multiplying $1-\kappa-\gamma$ is at least $A-1$. The sum $3.02/\sqrt{284}+5.25\cdot2.002$ is below $11$ and $11e^{-2.41}<.99$. Thus the strict normalized gap is retained. The Stirling correction has the stated sign and factor. The derivative lower bound in the paper is applied on the range $\gamma>0$. At an earlier endpoint one evaluates only that auxiliary lower bound, which increases with $\log m$. The script encloses each of the sixteen claimed floors between consecutive integers in units $10^{-12}$, including the especially close last classical entry $1.547054997979\ldots\cdot10^{-6}$.
* In the envelope argument, the small-$\lambda$ branch uses $|F^{(4)}|\le100$ along the real axis alone. The complex Taylor remainder still uses $2500$. Both cosine and Gaussian cost bounds hold. For the cubic sine check my implementation enumerates the six possible nearest maxima of the negative sine on $0\le z\le 8$, uses exact integer weights for the original mesh, and rounds each term upward in units $10^{-17}$. It gives $.71424343537720613$ including the tail. The split measure is nonnegative because $dz/z=du/u-2u\,du/(3-u^2)$ below one. At the far end $u\ge\sqrt3$ the phase derivative has constant sign and the transformed weight decreases. The estimate is valid on every subinterval and hence for the stated unimodal weights. All six costs in the dilation estimate are verified separately.
* For the finite product I used the original a37 angular and positive interval evaluators with a slightly enlarged rounded-weight width $2.002\cdot10^{-11}$. A uniform $2048$-cell check bounds the central curvature by the method in [product.md](../product.md). The derivatives have bounds $9.135,76.665$, and the central phase and both tails fit. Both extra-cap spectral excesses and entropy slacks hold with the new widths. Each long Fourier bound uses only one error row, so the change $10^{-5}$ works directly after verifying the original-error bound with the enlarged rounding width. The earlier packet argument extends because the short and long radial comparisons are uniform in the translated parameter. The polynomial prefactors are absorbed at the initial endpoint, and the respective linear log-budgets outgrow their logarithms.

## Replay

From the repository root run

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for f in audit packet
do
  taskset -c 13 venv/bin/python -B sprint/a55/wide/$f.py || exit 1
done
~~~

See [audit.log](audit.log) and [packet.log](packet.log) for directed values.
