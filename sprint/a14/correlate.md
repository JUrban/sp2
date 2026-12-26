# A correlated five-point estimate

This improves the [five-point packet argument](duplicate.md) by permitting a small positive correlation between the two copies of the final corner, implemented by a Gaussian integral. It allows $D\ge3.88832$. With [the finite slit theorem](../a15/slit.md) it gives, for every $n\ge2.1\cdot10^{28}$,
$$
 -\frac{\log_2\Delta_n}n\ \ge\ \tfrac12\log_2(2\pi/e)+2.3784\cdot10^{-11}.
$$
The benefit of the correlation is to tune the Gaussian parameter for the point eliminated by the spherical bound. Its determinant cost cancels exactly.

## Parameters and replacement estimates

Use the notation of [duplicate.md](duplicate.md), including the scaled inner product, and assume $q\ge .6366197$ and $m\ge10^{24}$. Set
$$
 \rho=.098,\qquad f_0=1/(1+\rho),\qquad
 \beta=\kappa+(2f_0-1)C^2/\kappa.
$$
This replaces the previous definition of $\beta$. The spherical count $B(L)$ now uses $.31830985$ instead of $.3183$. For $3.88832\le D\le4.237$ take the bounds
$$
 C>.90778,\qquad \beta>1.7152700,\qquad \beta/h^2<1.7026036.
$$
The short-region threshold $.67$ is replaced by $.669$ throughout. On the short shells use 20 intervals with margin $.00005$. On the long shells use 7481 intervals with margin $.0000015$ and the same margin beyond 4. Thus (2) in the five-point proof holds with the new short threshold and rate $.000001$ in the second bound, since $\log(7483)/m+10^{-7}<.0000005$ and [the finite spherical estimate](../a15/radial.md) applies on both radial covers. In the $J\ge.51$ tail the new $C$ exceeds $.9334$ with the same $.001$ rate. The [directed checks](correlate.py) use 156 intervals in $D$ to certify the scalar and matrix comparisons in this note.

## Correlation

Keep $Q_4$, $q_i$, $q_l$, $r=C/\kappa$, $M$ and $m_i=q_i-r q_l$ as in the five-point proof. On $.669\le |G|^2\le10$, $J\le .51$, replace the favorable corner criterion (4) by
$$
 2|p_i|^2-|m_i|^2\ge.3377\beta^2,
 \qquad p_i=m_i+f_0r q_l .
$$
The four-fold symmetry reduction applies since the average of its left side equals
$$
 [2(1-r+rf_0)^2-(1-r)^2] h^2|G|^2
 +[2(1+r-rf_0)^2-(1+r)^2] J/4 > .3377\beta^2
$$
by the interval checks. The first coefficient is positive since $0<r<1$, and the second is negative.

With the resulting restriction $\mathcal R$, define $L_{ijk}$ and use (5) exactly as before. Let $\gamma=1-\rho$. For each fixed $i,j,k$, average over one auxiliary vector $Y$ of density $(\kappa/\rho)^m e^{-m(\kappa/\rho)|Y|^2}$ against ordinary Lebesgue measure. Gaussian completion of squares gives
$$
 L_{ijk}=\gamma^{-m}\mathbb E_Y
 \sum_{l:\,(i,j,k,l)\in\mathcal R}
 e^{-m|q_l-\kappa Y|^2/(\kappa\gamma)}.
$$
Square this expression and apply Cauchy–Schwarz in $Y$. Completing the square again gives
$$
 L_{ijk}^2\le (1-\rho^2)^{-m}
 \sum_{l,l'}\exp\left[
 -\frac{m}{\kappa(1-\rho^2)}
 (|q_l|^2+|q'_{l'}|^2-2\rho\langle q_l,q'_{l'}\rangle)
 \right], \tag{A}
$$
where both copies obey the conditional restriction. Denote the quadratic form inside the exponential, after stripping $-m$, by $V$. Put $E_5=M+V$. Its half-gradient at $i$ and corresponding diagonal coefficient are
$$
 b_i=m_i+f_0r(q_l+q'_{l'}),\qquad
 \kappa-C^2/\kappa+2f_0 C^2/\kappa=\beta.
$$

Under the probability on $(l,l')$ proportional to the summands in (A) for a nonempty conditional set,
$\mathbb E\langle q_l,q'_{l'}\rangle\ge0$.
Indeed before integrating in $Y$ the two copies are conditionally independent and identically weighted, so the unnormalized expectation is an integral of squared norms. The pointwise identity
$$
 |b_i|^2=|p_i|^2+|p'_i|^2-|m_i|^2+2f_0^2r^2\langle q_l,q'_{l'}\rangle
$$
therefore gives $\mathbb E|b_i|^2\ge .3377\beta^2$. The upper bound $|b_i|\le20$ persists since $|q_i|,|q_l|,|q'_{l'}|<5$ and $0<f_0,r<1$. As $\beta>1.7$, the event $|b_i|^2/\beta^2\ge.337$ has probability at least $10^{-6}$. Thus the right side of (6) in the five-point proof now acquires the factor $(1-\rho^2)^{-m}$, with this modified five-point form.

## Cancellation of the determinant factor

Eliminate $i$ as before to obtain $N_4=E_5-|b_i|^2/\beta$. The path orders $(j,i,k)$ for $M$ and $(j,l,l',k)$ for $N_4$ still work, as certified in [correlate.py](correlate.py). The cofactor of $E_5$ is now
$$
 \frac{t\ell h}{\kappa}\frac{\kappa^2}{1-\rho^2},
$$
by eliminating $l,l'$ together. Indeed their block is $\kappa/(1-\rho^2)$ times the two-by-two matrix with diagonal 1 and off-diagonal $-\rho$. Thus the cofactor of $N_4$ is $t\ell h\kappa/((1-\rho^2)\beta)$. The extra factor $(1-\rho^2)^m$ from (3) cancels the prefactor in (A). The same proof now gives
$$
 \sum_{\mathcal R}e^{-mE}
 \le 10^3\sqrt{32}\,N(t\ell)^{-m}e^{-.0000005m}.
$$
Consequently (1) still holds at $m\ge10^{24}$ after multiplying this contribution by four and adding the short region and easy tails.

## Finite packing conclusion

Take $Y_0=3.951457$, $c=.318244$. The [replay](correlate.log) verifies $x(Y_0)-1/(4x(Y_0))>3.88832$, $p(1-b)>.6366197$ and $1/\pi-1.025Y_0^2 e^{-\pi Y_0}>c$, so the bank estimate follows from [the sharper inequality](optimal.md). The bounds $b<2\cdot10^{-10}$, $A>54000$, $|U|\le c/A<6\cdot10^{-6}$ still apply to all other parts of the [effective contour proof](../a15/slit.md). Use the same dyadic transfer as in the finite part of the five-point proof. We have $m b^{5/2}\ge\log m$ at $m=1.05\cdot10^{28}$ and thus for larger $m$. That proof therefore gives the stated gain since $(1-100\sqrt b)b/(2\log 2)>2.3784\cdot10^{-11}$.
