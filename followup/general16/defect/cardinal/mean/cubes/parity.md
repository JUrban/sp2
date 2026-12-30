# Dropping the parity assumption in the weighted binary bound

Let $C$ be any code of minimum distance four in the binary cube of dimension $n\ge2$. For $0<b<1$ put $\lambda=(1-b^2)^{n/2}$. I get
$$
 \sum_{v\in C} b^{|v|}\ \le\
 \frac{(1+b)^n+(1-b)^n}{2n}+\frac{n-1}{n}\lambda .
$$
Equality requires an extended perfect code containing zero.

Write $Af$ for the sum on immediate neighbors and set
$$
 h(v)=\int_0^b x^{|v|}(1-b^2+x^2)^{(n-|v|-1)/2}\,dx .
$$
Differentiation of $x^k(1-b^2+x^2)^{(n-k)/2}$ gives $b^{|v|}=(Ah)(v)+\lambda [v=0]$. At each $x$ the integrand is proportional to a product of $(1,r)$ with $r=x/\sqrt{1-b^2+x^2}<1$. Split each factor as $(1-r)(1,0)+r(1,1)$. Every nontrivial subcube splits into edges, so $h$ is a positive sum of equally weighted endpoint pairs plus a remainder $H$ at zero. Every edge can receive positive weight by averaging over pairing choices on the full cube. The mass $H$ equals the difference between the sums of $h$ over even and odd vertices, thus $nH=\lambda-(1-b)^n$ by the identity for $Ah$.

For an edge the union of the open neighborhoods of its endpoints is a disjoint union of diameter at most three. It takes at most one codeword. The remainder contributes $H$ only if a word of weight one is present, in which case zero cannot be present. Since $H<\lambda$, use the mass on odd vertices of $h$ for all edges plus $\lambda$ once. This gives the bound. At equality zero must occur, and every edge is tight, so each odd vertex has a code neighbor and each even vertex does not by propagation from zero. The same bound at $b=1$ is the usual count.

Consequently the Gaussian estimate should hold on $\mathbb Z^{16}\cup(h+\mathbb Z^{16})$ with **no** parity assumption on either class. A monotone coupling of parity distributions uses their likelihood ratios compared with distributions shifted by one. This works also for many weights other than the Gaussian.
