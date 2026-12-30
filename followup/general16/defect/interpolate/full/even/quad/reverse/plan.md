# Reversing all the bands after contact

05:19 UTC. Write $f$ for the original modular function with $f(0)=1$, $A$ for the contact kernel and $C=24576/5$. Then
\[
           G=C f-A
\]
is positive definite and has **opposite** signs to $f$ at all squared radii $s>4$, with $G(2)=1$, $G(0)=2976/5$ and $\widehat G(0)=16 C$. The constant is best possible. Thus on an even-distance packing the contact adjacency eigenvalues are in $[-2976/5,4320]$. Average contact deficit bounds density deficit. A sharp upper bound follows for all packings with squared separations in
\[
           \{4\}\cup[6,8]\cup[10,12]\cup[14,16]\cup\cdots
\]
if the mean contact number is at most 4320.

Proof of the kernel facts. On the Fourier side $f$ has coefficient $2/\pi$ with seed $\psi$. Above squared frequency one the quotient $X/\psi$ is one plus twice the mean of $(1-u^2)/4$ under weights $u^2/(1+h(1-u^2)/4)$ on $0\le u\le1$. This lies between one and $6/5$, with limit $6/5$ at small height, which controls large frequencies. At squared frequencies below one $X-\psi=J(1/3-2M_0(h))/h$. This is bounded above by $1/(48q)$, using Jensen's inequality $6 M_0(h)\ge 1/(1+h/10)$ and $(16q/(abc)-1)h\le10$. The last bound follows from $16qJ<1$ below height one as in the matrix proof, and from the product bound $16q/(abc)\le1+14q^2$ for $q\le1/23$ and $h\le1/(16q)$ otherwise. The growing pole alone continues negatively. On the physical side for $s>4$ compare integrands $X_p$ and $K$. With $t=\cos\alpha$, $v=\sin\alpha$, $D=v-\alpha t$, positivity of $X_p-6K/5$ reduces to $(15-6v^2)D-5v^3>0$. Its derivative is $9v((3-2v^2)\alpha-3vt)>0$.

The contact constraint on one star in the complementary allowed bands amounts to inner products in $[-4,-3]\cup[-2,-1]\cup[0,1]\cup\{2\}$. An LP polynomial $(t-1)(t+7.9)t(t^2-1)(t^2-4)$ gives slack except for multiple points near the antipode. Each cap has at most eight points, and the large caps are close to regular simplices. Initial LP tests of arbitrary odd harmonics fail already for the eight-point cap with $t=-3$. Options are a sharp three-point star bound, a count of the actual cap geometries, or proving a restriction on how they can be distributed. Keep the mean target as an alternative.
