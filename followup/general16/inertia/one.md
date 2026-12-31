# Admit squared frequency one and try radius six

Working calculation, 02:51 UTC on 31 December. See [descent](descent.md).
Assume density $\rho\ge1/16$, and visible squared frequencies through 36 all
integral. Write $M_j=\sum_{S_j}m_k$, $M=M_2$. Put
$W(r)=2700000r^{-7}e^{-7.68r}$ and let $\Theta$ be the sum of $Wm$
at nonintegral squared frequencies. Targets for verification follow.

- $|T|\le W$ past radius six, $|\widehat C|\le5|T|/1536$ there, where
  $C$ is [cardinal](../defect/cardinal/cardinal.pdf). Its first two
  transformed entries are 16 and **1/2**. Thus $M_1\le 5\Theta/768$,
  $4320+120M_1-M\le\Theta$. For any mark on the sites the sum of its
  squared Fourier coefficients through $R\ge6$ costs at most $28R^{16}$
  times the mark's mean square by a Gaussian. Thus $W$ past six costs
  $B=11\cdot10^{-6}$ by layer cake. Include the factor $1+7/(7.68\cdot6)$.
- At squared difference one the degree seven interpolation polynomials
  for coincidence and antipode both take value 540. The first gives
  $E=4320M+540S-M^2\ge0$ for the triple sum $S$ across that edge.
  The second still controls the mean square phase errors for steps
  $h=2k$ and $2h$ together by $80E/(4320M)$. Here $E$ is the sum of
  squared feature norms weighted by the first polynomial coefficients,
  after centring the constant term at $M$.
- Reindex $S$ as the cross product of character sums on $S_1$ and
  $S_2$ with squared difference two. Interpolate the latter indicator
  using $-2t(2t-\sqrt2)(2t+\sqrt2)(4t+\sqrt2)/3$. This puts the
  constant term at $2MM_1/9$, **exactly** cancelling $120MM_1$.
  The synthesis bound for $S_1$ is 480 by a nonnegative Gegenbauer
  expansion. Cauchy gives $|S-2MM_1/9|\le\sqrt{174M_1E}$, hence
  $E/M\le80\Theta$.
- Weight the descent by $p(t)=(t^2-1/4)^2(t^2-2)$ for $t>\sqrt2$,
  zero otherwise, with $t=h\cdot\xi/|\xi|$. The moments force mean
  at least $.0345$ since the uncut polynomial has constant $7/96$
  and weighted coefficient norm below 8. The incoming cost is below
  $.009\Theta$ using $d_j(t)=jt+\sqrt{36+j^2(t^2-8)}-6$ as a lower
  bound on the decrease in radius ($j=1,2$). For $j=2$ at most half
  of the directions have $(\xi-2h)\cdot h<0$, and otherwise the
  decrease is at least $t$. Verify that $p(t)e^{-7.68d_j(t)}$ is
  below $.001,.015$ respectively and $p(t)e^{-7.68t}<.0001$.
  The marked error costs at most $361B\cdot80^2\Theta/4320$.
  By the triangle inequality the three constants force $\Theta=0$.
- For the small-height estimate on $T$ use $R^3(\mathcal X-\beta/5)=
  -v/15+(D-v^3/3)(1/v^2+1/(2v^4))$ and
  $D-v^3/3\le2\alpha^5/15$, $v=\sin\alpha$, $D=v-\alpha\cos\alpha$.
  The first order terms cancel. The coefficient is bounded above by
  $24000 y^6 e^{-3\pi/(4y)}$ for $0<y\le1/2$ after dividing by $R^3$.
  Use the Gaussian in $\log y$ to dominate the Laplace integral.

The small constants still need checking against the exact modular formulas.
