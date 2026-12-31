# Classification target

Fix $\alpha>0$, harmonic oscillator $-\Delta+4\alpha^2 |x|^2$, $s=|x|^2,t=|y|^2,u=|x-y|^2$, $T=(s+t+u)/2,U=s+t-2u$, and $D=st-(x\cdot y)^2$. Look for cyclic zero-sum symmetric polynomials times $\exp(-2\alpha T/\sqrt3)$ which are diagonal in oscillator degree.

* Commuting with the oscillator gives the scalar equation $3P_{TT}-4\sqrt3\alpha P_T -12P_{UU}-2(d-1)P_D-4DP_{DD}=0$. The highest part for weights $(1,1,2)$ is independent of $T$, and cyclicity forces it to be a multiple of $UD^k$. This gives one extra dimension at every odd degree and no others. A parameter derivative of $U e^{-bT}{}_0F_1(;(d-1)/2;(3b^2-4\alpha^2)D/4)$ supplies each degree.
* If the highest degree is greater than one, expect infinitely many eigenvalues of both signs. The ratios to the eigenvalues for $U$ along a parabolic sequence $j^2/n\to c$ in radial and angular degrees $(n,j)$ should approach a generalized Laguerre polynomial after dividing by $n^k$. Test this independently.
* This does not address off-diagonal kernels. For example $U^2-2(T^2-3D)$ is cyclic with positive leading symbol on $y=\bar x$. Inspect that extension before deciding whether diagonal identities can improve the packing comparison.
