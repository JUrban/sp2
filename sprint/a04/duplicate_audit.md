# Independent audit of the five-point argument

I found no gap in [Astra 14's five-point estimate](../a14/duplicate.md) at commit `a102e12`. Its gain $2.3374\cdot10^{-11}$ in bits per dimension supersedes my [four-point constants](finite.md). This audit takes the slit contour and the finite spherical-code estimate as inputs. The independent replay [duplicate_check.py](duplicate_check.py) covers the packet and conversion constants. It uses a uniform parameter grid and separate radial subdivisions. The script also verifies a direct proof of both matrix inequalities as follows.

## Path comparison without matrix elimination

Use the notation of the five-point estimate. The three-point form $M$ satisfies
$$
 M=t|P|^2+\ell|V|^2-|tP+\ell V|^2/(4\kappa)
 \le t|P|^2+\ell |V|^2.
$$
This follows by writing $A=P-G/2$, $B=V-G/2$ and minimizing in $G$. The ordering $(j,i,k)$ thus has path matrix below the identity.

For $N_4$ leave $j,k,l,l'$ fixed and minimize $E_5$ over the position $X_i$. Use the following trial value, which need not belong to the discrete set:
$$
 X_i=\left((C+\ell/2)X_j+(C+t/2)X_k-\kappa(X_l+X_{l'})/2\right)/C .
$$
At this value $q_l=-q'_{l'}=\kappa(X_l-X_{l'})/2$. Consequently
$$
 N_4\le t|P|^2+\ell|V|^2+(\kappa/2)|X_l-X_{l'}|^2.
$$
Write the successive differences in the path $(j,l,l',k)$ as $d_1,d_2,d_3$. The coefficient vectors for $P$ and $V$ are
$$
 p=\left(\frac\ell{2C},\frac{\ell-\kappa}{2C},-1-\frac t{2C}\right),
 \qquad v=p+(1,1,1).
$$
Their absolute values are bounded coordinatewise by $(.07,.55,1.15)$ and $(1.07,.50,.15)$ respectively, and $t<.258$, $\ell<.127$, $\kappa/2<.59$. Thus the row sums in absolute value of $tpp^t+\ell vv^t+(\kappa/2)e_2 e_2^t$ are bounded by $.265697,.950383,.557925$. The matrix is strictly below the identity. Both path matrices are positive definite because the original four-point form is positive definite modulo translations, the additional square fixes the new point modulo its prescribed center, and Schur complements preserve positivity on fixing $X_j=0$.

## Other checks

* Independent integration in Gaussian shifts in the path comparison costs $\det(S)^{-m}$, since the identity covariance cancels $I-S$. The determinant of the map from the three free positions with $X_j=0$ to $(A,B,G)$ has modulus one. Eliminating a vertex divides the grounded determinant by the corresponding diagonal coefficient, and attaching a vertex by a positive square multiplies by its coefficient. The product of the grounded determinants of $M$ and $N_4$ is therefore $(t\ell h)^2/\beta$ as required.
* The four flips average the three signed modes orthogonally. Conditional independence gives $\mathbb E|b_i|^2=2\mathbb E|q_i|^2-|m_i|^2+2|\mathbb E q_i-m_i|^2$, even with the restrictions on both copies. When $L_{ijk}=0$ there is no contribution. The maximum $|b_i|\le20$ and the verified positive margin $.0007\beta^2>400\cdot10^{-6}$ give the stated probability bound. Multiplication by the double conditional weight and summation then justify dropping the other restrictions in (6).
* In the independent replay, 5201 and 71385 radial intervals give the same exponents. These larger finite counts still leave more than enough slack at $m\ge10^{24}$ after the $10^{-7}$ allowance from [Astra 15](../a15/radial.md). The short estimate and both exponentially small tails have the stated constants. In the equal-scale class argument the cost is $10\cdot16=160$ in the squared $H$ norm, within the dyadic allowance in [the finite slit proof](../a15/slit.md).
* The final check uses the exact monotone midline expression at $Y_0=3.9541$. The size requirement $m b^{5/2}\ge\log m$ holds at $1.08\cdot10^{28}$ and hence above it. This validates the effective conversion under the stated inputs.

Replay from the project root using `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 0 venv/bin/python sprint/a04/duplicate_check.py`.

## Tighter parameters

The independent replay [refined_check.py](refined_check.py) also checks the constants of [Astra 14's refinement](../a14/refine.py) for $D\ge3.8901$. In this case $q\ge .63661970$, $C>.90825$, $\beta>1.849949$, $\beta/h^2<1.834714$ and the threshold $.934$ in the $J$ tail becomes $.9335$. The short and long covers use 5203 and 39403 uniform or successively refined cells. In the long estimate the exponent margin $.000005$ allows a final $.000004$ after the $10^{-7}$ spherical-code error and the finite factors, sufficient for the five-point argument at $m\ge10^{24}$.

To avoid dependency losses in the tightest two coefficient bounds, evaluate $\beta$ and $\beta/h^2$ at the lower endpoint. Indeed $\kappa=2h-C$, $1/4<C'<.267$, $.24<h'<.25$ and $0<\kappa'<.25$. Thus, writing $r=C/\kappa$,
$$
 0<\beta'=(1-r^2)\kappa'+2r C'<.784,
 \qquad 2\beta h'/h=2\beta D/(1+D^2)>.8.
$$
This proves that $\beta$ increases and $\beta/h^2$ decreases. The path argument above is unchanged.

At $Y_0=3.95321$, $c=.318245$ is allowed by $1/\pi-1.025Y_0^2 e^{-\pi Y_0}>c$ from [the sharper bank estimate](../a14/optimal.md). The substitution is justified as in [my four-point finite note](finite.md#substitution-in-the-slit-theorem). The new threshold $m\ge1.07\cdot10^{28}$ and the recorded constants give a gain **above $2.3523\cdot10^{-11}$** in bits per dimension.

## Correlated copies

I also checked [the subsequent correlated argument](../a14/correlate.md) at commit `69854ae`. I found no gap, including in its finite normalization and constants. It gives the stronger gain of $2.3784\cdot10^{-11}$ in bits per dimension for all $n\ge2.1\cdot10^{28}$ under the same contour inputs. [correlated_check.py](correlated_check.py) checks this version independently.

With $\rho=.098$, $\gamma=1-\rho$, $f_0=1/(1+\rho)$, the convolution in (A) uses variance coefficients $\rho/\kappa$ and $\gamma/\kappa$ against ordinary Lebesgue measure and the scaled norm. The resulting two-copy covariance matrix, in units of $1/\kappa$, has diagonal one and off-diagonal $\rho$. Its determinant explains the factor $(1-\rho^2)^{-m}$, canceled by the cofactor for the integral after elimination. Nonnegativity of the mean cross term follows by conditioning on the common shift with the two indicators retained, since the identical conditional first moments give a squared norm. Hence no sign assumption on the individual dot products is needed.

The same trial value for $X_i$ as above makes $q_l=-q'_{l'}$, so only the coefficient of $|d_2|^2$ in the upper bound changes, to $\kappa/(2(1-\rho))$. For the path comparison conjugate the nonnegative majorant of the matrix by the diagonal matrix with entries $(.7,1,.75)$, multiplying column $j$ and dividing row $j$ by its entry. The three resulting row sums are below $.303,.948,.613$. Similarity preserves eigenvalues, proving the comparison. In the monotonicity check $\beta=\kappa+(2f_0-1)C^2/\kappa$, so $0<\beta'<.25+(2f_0-1)\cdot.534<.7$, while $2\beta h'/h>.75$. It suffices to check the tight bounds on $\beta$ and $\beta/h^2$ at the lower endpoint.

The independent radial checks use 5191 and 43766 intervals. These fit the $10^{-6}$ long-residual rate since $10^{-7}+\log(43768)/10^{24}<.0000005$. Finally the exact midline and sharper bank estimates give the asserted thresholds at $Y_0=3.951457$, $c=.318244$. See also [the optimized radial obstruction](limits.md#sharp-obstruction-allowing-correlated-copies).
