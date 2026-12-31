# An inequality on 130 moments and a warning about the model

[Parent wave paper](../profilewave.pdf) · [Wider wave](../broad/README.md) · [A full positive Fourier pair](../genuine/README.md) · [Two Gaussian tests and their limits](../onepair.pdf)

This was our first continuous comparison with one Gaussian polynomial. The wide wave admits a lower bound at **all** squared frequencies by $\Phi(s)=e^{-\pi^2s/2}P(s)$ with $P$ of degree 129. No discretization of the packing spectrum is assumed. The numerical example from [model.txt](../lens/model.txt) fails this comparison, even if a smooth tail is added. A test of degree just 17 already rules out that example by separation alone. For a test beyond the full pair conditions see the [next example](../genuine/README.md).

## Statement and proof

Keep the notation of the parent wave paper. Use bandwidth .2, $\delta=.0461$, $L=70$ and angular degrees 0 through 190 as in the wider wave proof. The constants for the two clipping steps and the other kernel inputs are those of the parent paper. Use $\rho$ for number density, $r=.09487804109699087$, $b=\rho/r$. For periodic packings $0<b\le1$ by the [current density theorem](../../../tapered/README.md). Write $\nu=m/b^2-\delta_0$ where $m$ includes the origin with mass $b^2$. Thus intensities away from zero use probability normalization. In a limit one subtracts only a single unit mass even when more has accumulated there.

The following inequalities hold with $R_0=\widehat R(0)>6758$,

$$
 b\int\big(\Phi+(1-b)R_0 \Psi\big)\,d\nu\le 57850000,
 \qquad b\int \Phi\,d\nu\le57850000.
$$

Here $\Psi$ has the same Gaussian and a polynomial of degree 128. The second inequality follows by retaining $w^2$ in place of its minorant $\Psi$ before dropping the entire term. Both are statements about fixed linear combinations of the 130 moments and the density. For instance, the respective scores $\int \Phi\,d\nu\ge58270000$ and $\int \Psi\,d\nu\ge7383$ imply $\rho<.0911$. The left side with both scores replaced by their thresholds is concave in $b$, and both endpoints of the remaining interval contradict the bound. Two other thresholds are in [power.log](power.log).

To see this use the actual means in Section 2 of the parent paper, replacing $J_g$ by $\mathcal T g-b\widehat g(0)$. The spatial majorants still work, as checked by [power.py](power.py). This drops all zero modes from the squared errors and the mixed term, and gives $bR_0 M$ in place of $R_0 M$. After dividing by $b$ the upper allowance excluding the spectral terms is
$$
 t_*^2+\gamma r\int Zp^2+10+10^{-8}(c_D+c_1+2c_2)<57850000.
$$
Here $c_D,c_1,c_2$ are the respective coefficients on $D^2,e_1^2,e_2^2$ after applying Young's inequality. The lower score on nonzero frequencies is $Y+(1-b)R_0 w^2$ where $Y$ is the integrand at $b=1$. The explicit formula and actual-mean argument are also in the companion paper linked above. Smooth compact cutoffs in the parent paper suffice. In each transition region the score is concave in the selector or affine in the cutoff, so testing both endpoints suffices. Outside the final cutoff we need $P\le0$. These arguments apply also to arbitrary packing limits via the Schwartz functions $\Phi,\Psi$ and the window argument of Section 6 of the parent paper.

* [angular_input.py](angular_input.py) checks [angular.json](angular.json) with absolute error sum less than $10^{-10}$ in the base and upper bounds on all costs. The actual polynomial used in the score subtracts this error from the base constant.
* [polynomial.py](polynomial.py) uses the 65 quadruples $(a_i,g_i,c_i,d_i)$ in [polynomial.json](polynomial.json), with columns nodes, weights, values, slopes. The polynomial is $\sum_i g_i(c_i+d_i(s-a_i))\prod_{j\ne i}(s-a_j)^2$. All numbers are decimal rationals. It is negative on $[32.4185,\infty)$. The size estimate in the script is an extra diagnostic.
* [minor.py](minor.py) bounds $\Phi$ by $Y$ pointwise. It multiplies out exponential polynomials, changes variables to $x_s$ inside the wave, uses the cosine expansion for the two compact profiles and interval Taylor estimates for the exponentials on closed cells. It recursively subdivides until a polynomial is positive by coefficient sums. [cross.py](cross.py) repeats the comparison with different cells, building $P$ by the product rule and squaring the individual fields.
* For $\Psi$, put $z=s-q$, $c=\pi^2/2$ and let $J$ be the 62 indices with $|a_i-q|>.25$. Take $h(z)=(1-\tau z)\prod_{i\in J}(1+z/(q-a_i))$ with $\tau=(6-c)/2+\sum_{i\in J}1/(q-a_i)$. Then
$$
 \Psi(s)=e^{-cz}(1-z^2/.199^2)h(z)^2.
$$
  It is nonpositive off the central interval. Inside, $e^{(6-c)z}h(z)^2$ is log concave, has derivative zero at zero and takes value one there. All factors of $h$ are positive on that interval. Hence $\Psi\le w^2$.
* [real.py](real.py) computes the spatial Fourier transform, and a separate affine inequality using the original means. To check the latter set $H=rR_0\int p^2$ and $Z_0=c_D R_0^2+c_1\widehat E(0)^2+c_2(\widehat g_+(0)^2+\widehat g_-(0)^2)$. In those means $Y(0)=-Z_0-H$, with $\Phi(0)\le Y(0)$. Thus $\int\Phi\,dm\le b(57850000-H)+(1-2b)Z_0-b^2(Y(0)-\Phi(0))$. Replacing $-b^2$ by $1-2b$ gives the constants in the log after Poisson summation. The actual-mean inequalities above are simpler.

## Why this test on the model is inconclusive

For both scores take the 716 entries literally with either no further mass or the measure $8\operatorname{vol}(B_1)s^7\,ds/r$ from $32.42$ onward. The first score exceeds 58272000 and the second exceeds 7383.79. But [core.py](core.py) gives a much cheaper test. Write $u=|x|^2/4$. For an explicit polynomial $h$ of degree seven, the function
$$
             e^{-8u}u^2(u-1)h(u)^2
$$
vanishes at zero and is nonnegative at all allowed nonzero distances. Its transform is a Gaussian times a polynomial of degree 17. The integral of the transform against either model **including** the unit atom at zero is below $-.49$. A feasible pair would give a nonnegative integral. This is a defect of the data used to design the test. The next comparison uses an actual positive Fourier pair.

With Python, python-flint and assertions enabled, from this directory run

    python -B ../lens/physical.py
    python -B angular_input.py
    python -B minor.py
    python -B cross.py
    python -B power.py
    python -B real.py
    python -B core.py
