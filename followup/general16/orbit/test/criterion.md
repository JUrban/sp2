# Using the exceptional-pair inequality in a density bound

This is a sufficient condition for the [general method](../../../solo16/universal/criterion.md). Take separation one, or equivalently use squared distances divided by four for balls of radius one.

Let $T=1.61$ and $w(r)=(T-r)_+/(T-1)$, with the argument here a squared distance. Choose functions taking values in $[0,1]$ as follows.

* $h(r)=w(r)f(r)$, with $f$ supported in $[1,1.00004]$.
* $k$ is supported in a bounded window in $[1.99984,\infty)$.
* $a(d)$ equals one outside the [nine bands](../README.md).

Let $C=7300$ and $D=1/100$. For a periodic packing, average the following expression over centers $O$ in a fundamental domain. Write $r_p=|p-O|^2$, $d_{pq}=|p-q|^2$ and let $p,q$ range over all other centers. Then

\[
 D C^2
 +\sum_p\left(D(1-2C)h(r_p)+29k(r_p)\right)
 +\sum_{\{p,q\}}h(r_p)h(r_q)
       \left(2D+a(d_{pq})-2k(d_{pq})\right)
\]

has nonnegative mean. In the last sum the pairs are unordered and distinct.

## Proof

Mark each unoriented near contact independently with probability $h(r)$. These marks need not be periodic. At $O$ let $X$ consist of its marked neighbors, $n=|X|$. For each endpoint $y$ in the support of $k$ count the common neighbors with both edges marked. Denote the count by $m_y$. It is at most 30. If it equals 30 all the geometric near contacts shared by $O,y$ are present.

The proof of the [contact shell bound](../cap/caps.pdf), Section 3, still applies with this $X$ and with the families having $m_y=30$. The upper bound on the number of families containing one point is inherited, as are the estimates on a point compatible with a family. Thus if $H$ counts exceptional pairs inside $X$,
\[
 \sum_y k(r_y)(m_y-29)
 \le\#\{y:m_y=30\}
 \le H+D(n-C)^2.
\]
Here the family count is only over the window under consideration.

Take expectations, using $a$ to majorize the exception indicator. Expand $n^2=n+2\binom n2$. The expectations of the negative terms $-k(r_y)m_y$ can be grouped by the apex where the two marked edges meet, on averaging over the lattice of periods. Each resulting triangle contributes twice, once from each endpoint of its longer edge. The positive terms are counted at $O$ directly. This proves the claimed sign.

## In the kernel criterion

Multiply by $\eta\ge0$. Add $\eta DC^2$ to the center cost, $\eta D(1-2C)h$ to the short diagonal and
\[
 \eta f(r) f(s) [2D+a(d)-2k(d)]
\]
to the angular kernel before testing triangle signs. Keep the original Fourier test. In the sign condition on long edges and in their shares use $H_{\rm rad}(d)+29\eta k(d)$ in place of the original radial $H_{\rm rad}(d)$. The proof above permits the changes together. When applying the radial replacement lemma, retain this new term in both radial expressions on the relevant support.

The preliminary numerical trials do not enforce the changed ray sign during optimization. It would have to be checked in a proof along with all new breakpoints.
