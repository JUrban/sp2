# Audit of the 2.0315 contour and two-scale crossing

The [new contour](../../lead/final/README.md), [two-term correction](../../lead/final/crossing.md) and [certificate](../../lead/final/cert.py) pass my review. I take [the new packet theorem](../../a37/ratio/README.md) as input, checking its range, off-circle transfer and normalization here. The underlying [crossing estimates](../lower/audit.md) and [preceding contour](../shallow/README.md) were reviewed separately. The original source replays with the published log at 0e37b10. In the initial draft the printed tip ratio used a variable overwritten by the height loop. The source now prints the correct value. The threshold assertion was unaffected.

Independent integer intervals give
$$
 b\in(3.22798199307804,3.22798199307805)10^{-6},\qquad
 \frac{-\log_2\Delta_n}{n}>.604402861660426671\qquad(n\ge 2\cdot10^{16}).
$$
All seven eleven-place decimal floors in the table pass both sides of their rounding intervals. The finite estimate is monotone within each of the two dimension ranges because $(3.35+\frac12\log\tau)/\tau$ decreases. The coefficient drops from $3.65$ to $2.41$ at the second range, further increasing the gain. This includes odd dimensions.

## Exact polynomial checks

[polygon.py](polygon.py) imports only the literal rational data by syntax-tree extraction. The slope factor is exactly $1.108977125312$. All 53 pole locations satisfy the same strict tests as in [the preceding audit](../shallow/README.md#exact-polygon-certificate), including containment and $B+T<1$. The vertices give $0\le X<V$ at $V>0$. The total variation in $X$ is $.506$, so the image length is at most $.3(.55+.506)<.32$.

Here are the changes in the exact proof. Use $D=10^{12}$, $s\in[0,\infty]$, $H=D(1+s)$, $v=D(V_0+sV_1)$, $x=D(X_0+sX_1)$. Then $V=v/H$, $X=x/H$. Set
$$
 q=H^2+x^2-v^2=QH^2,\quad p=2(v^2-x^2)H^2-(v^2+x^2)^2=PV^2H^4,\qquad
 q_*=qH^2+x^2v^2=(Q+X^2V^2)H^4.
$$
After multiplying the new height inequality by $200000H^{10}V^2$, the polynomial is
$$
 99999p(2H^4+p)q-193600xvH^8 .
$$
Divide $p$ and this polynomial exactly by $s^2$ on the first segment to test the limiting ratio at the tip. For each of the 106 summands of $J$ put $y=v\pm BH$, $w=x^2+y^2-(TH)^2$. Add the fractions
$$
 \frac{dH^2w}{w^2+4(TH)^2y^2} .
$$
Their denominators are positive by $T<X(B)$ as a zero would require $V=B$ and $X=T$. The resulting unreduced fraction $N/L$ gives the final sign tests
$$
 N>0,\qquad
 (99999q_*^2-1325000xv^2H^5)L-100000q_*^2N>0.
$$
The degrees are 424 and 432. The coefficient of $xv^2H^5$ follows from multiplying $13.25XV^2/(Q+X^2V^2)^2$ by $10^5q_*^2$. Both polynomials, as well as the five geometry polynomials on each segment, have nonnegative integer coefficients and positive constant and leading coefficients. Therefore each has strict sign on all $[0,\infty]$ after division by the corresponding power of $1+s$. This verifies all 140 signs on whole segments with no subdivision or floating point. See [polygon.log](polygon.log).

## Folded geometry and bank budget

All deleted points have $|\Im w|\ge Y_0$. Indeed $P$ increases on decreasing $X$ at fixed $V>0$ and $|\zeta|^4=1-PV^2$. The upper inverse branch is analytic near the tip with $w(a)-w(0)$ of order two, so the tip need not have a nonzero inverse derivative. The remaining topology and the real-part signs on both extensions are those in [the earlier review](../shallow/README.md#domain-and-pole-transfer). The rational poles remain strictly off the boundary. The extension left of zero is also controlled by reflection. The estimate on $X/Q$ used to control the interior displacement holds since $X^2+V^2<.36$.

The improved denominator in the angular bound follows directly from $|\zeta|^2\le1$ as in the paper. An independent check is to set $z=2XV/Q$. Then $0\le z<2\pi\cdot.04$, and
$$
 \frac{d}{dz}\left(\frac{z}{1+z^2/4}-\arctan z\right)
 =\frac{z^2(4-5z^2)}{16(1+z^2/4)^2(1+z^2)}\ge0.
$$
Thus $|\arg\zeta|=\frac12\arctan z\le XV/(Q+X^2V^2/Q)\le XV/(Q+X^2V^2)$ since $0<Q\le1$. Also $|\arg\zeta|\ge.99999\pi|u|$ by the original angle estimate. At $X=0$, $u=0$ and direct equality in the budget suffices.

[scalars.py](scalars.py) uses the [fixed-point integer enclosures](../product/README.md) in units $10^{-40}$. The tip ratio exceeds $2.031501749998$ and the admissible bank constant exceeds $.312429150172$. For the ratio derivative put $t(y)=e^{-\pi y}$ and $q(y)=y^2+1/4$. The derivative factors as
$$
 (1+t(y)^2-2\pi q(y)t(y))\left((1-2yt(y))^{-2}+\frac1{4(y+t(y)/2)^2}\right).
$$
On every interval $[l,r]$ use $q(l)t(l)$ in the negative term, drop the positive $t(y)^2$, and use $rt(r)$ and $r+t_*/2$ in the second factor. This is valid since $qt$ and $yt$ decrease. Just sixteen equal subintervals give a lower bound above $1.024773$. The argument estimate on either side remains valid since the rational angle increase is at least $.05u^2$ and the correction costs less than $.013u^2$.

The logarithmic modulus derivative bound $1/q(y)-6.21t(y)$ decreases, since $Y_0/6.01^2>6.21\pi t_*$. In fact by [the single-height estimate](../shallow/README.md#a-single-height-suffices-for-the-modulus-bound) the bound with the extra factor $\sqrt{q(y)+.04^2}$ still decreases. Thus the modulus derivative is below $.2005$ and the loss coefficient is below $.441999$. The full logarithmic curvature bound, including the term $2\pi^2t_*^2/(1-t_*)^2$, is below $.008624$. The phase credit is above $.410398$ in units of $(\pi u)^2$. Using the paper's conservative $.4$ and $.4425$, the required multiplier for $XV^2/(Q+X^2V^2)^2$ is below $13.243487$, covered by $13.25$. The unchanged real and complex derivative estimates for $U$ pass with $A>410$ in place of $412$. In particular the $j$ term alone still gives $-U'\ge.9b$ near 1.

## Packet transfer

The gap $q_0$ exceeds $(2/\pi)(1-b)>.636615$. The first-quadrant condition follows by the rational argument estimate. The two-sided annulus follows from $.208\cdot .04<\log(1.01)$ and $1/1.01>.99$. The packet condition follows from $1.024\cdot.242=.247808>1.23\cdot.2005=.246615$, using $(1-\sigma)_+\le|\log\sigma|$. The actual transfer with coefficient $1.23$ works at $D_0=2.0315$. In the notation of [the packet proof](../../a37/ratio/README.md#long-intervals-and-residual-transfer), $D_0/R_{D_0}>.897$, $R_{D_0}<2.265$ and $R_{D_0}-D_0<.233$. For $\sigma<1$ the lower bound on $4(h-h_0)/(1-\sigma)$ is now above $.0041906$. The argument at fixed $g$ followed by comparison of cap costs at $\kappa'\le\kappa_0$ from [the earlier slope audit](../new/audit.md#update-on-the-shallower-slope) applies unchanged. For $\sigma\ge1$ one has $1.2\cdot.233<(D_0-1-.005)/2$ for the multiplier comparison. The normalized packet constant plus diagonal is $301<m^2$. The boundary estimate using $10m^2$ still applies since all bank and detour linear penalties exceed $.57b^{3/2}$ and
$$
 10m^2e^{-m(.04-1.44\sqrt b)b^{3/2}}<.001 b .
$$
The scalar check verifies this at $m=10^{12}$, where the exponent magnitude already exceeds two and grows faster than $2\log m$.

## Two-scale correction

I also checked [the modified left-edge proof](../../lead/final/crossing.md) for its full stated interval $3.1\cdot10^{-6}<b<3.3\cdot10^{-6}$ and $m\ge10^{16}$. [correction.py](correction.py) uses the worst endpoints throughout, including $\tau\ge96100$. This gives $\eta<.004843$ and $\eta>2b$.

For a summand $-kb^2z/(v\rho+z)$ rewrite it as $-kb^2+kv\rho b^2/(v\rho+z)$. The real part is nonpositive on $\Re z\ge0$ and decreases at fixed real coordinate as $|\Im z|$ increases. Dividing the suprema of the first three derivative magnitudes by $\rho b,b,\rho$ gives respective upper coefficients $1.155$, $2.0678125$ and $6.180732421875$ after summing. The old optional right-half first derivative bound $35\rho b^2$ would not follow with the large scale 32. The source correctly dispenses with it. The global first derivative already gives $1+2.41\rho<1.01$, and $|h''|\le10b$ gives $10+2\cdot1.01\cdot38<87$ in the curvature calculation. A direct right-half bound would be $517\rho b^2$ if desired. All signs for adjusted-energy descent survive since the rational first derivatives are negative at real points.

The real saddle lies in $(-1.01b,-.98b)$ by the endpoint derivative bounds. The stated lower Taylor estimate for $F(s_0)$ follows by $U(0)=0$, $U'\le b$ and integration of the rational and linear derivative bound from $s=-2b$. Minimizing the quadratic gives the additional cubic cost $2.41^2/2$ besides $(88/6)(1.01)^3$, totaling less than 22.

On the displaced edge, $R(t)$ is increasing. For $|y|\ge.07$, $t>1480$ gives upper cost below $-1.3275b^2$. For $.01\le|y|\le.07$, use the radius $.44$ Cauchy estimate $|U'''|\le6b/.44^2<32b$. Since $U'(0)=b$, $U''(0)=0$, horizontal integration from $\Re U(iy)=0$ costs at most $32(d^2+y^2)b^2$ beyond $-2b^2$. This gives upper cost below $-.8806b^2$ after $R(30)$. For $|y|\le.01$ and $t\ge1.12$, the original $.01b^2$ estimate gives upper cost below $-.5385b^2$ after $R(1.12)$. All three are below $C$.

Finally for $t\le1.12$ write $v=1+\eta-.84t$. Here $v>2b$, so the lower estimate of the real gap uses the positive branch. Expanding $(v-2b)^2/(2(1+bv))$ gives at most $(2v+v^3/2)b<4b$ loss from $v^2/2$. Also
$$
 v^2/2\ge .5+\eta-.845t+.3528t^2,\qquad
 (.845-.3528t)(1+t)\le .845+.4922^2/(4\cdot.3528)<1.016671.
$$
The first rational term alone pays the required height losses. With the old $86b^3$ Taylor cost this yields $C=(-.5-\eta+90b)b^2$. Subtracting the real minimum estimate cancels the $112b$ and $2.41\rho$ terms in $\eta$, as required by the original reconstruction. The remainder of the proof uses the unchanged derivative and contour conditions.

## Replay

From the repository root with python-flint installed, run

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for check in polygon scalars correction
do
  taskset -c 2 venv/bin/python -B sprint/a52/final/$check.py || exit 1
done
~~~

See [the exact polynomial log](polygon.log), [the geometric and gain checks](scalars.log) and [the two-scale estimates](correction.log). These computations support the mathematical proof. They do not formally verify it.
