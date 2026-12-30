# A single moving pole

04:21 UTC. Write $\lambda=a/b$, $h=c^2/(ab)$, $J=c/(a^2 b^2)$ and $\psi=-\Phi\ell-2/(abc)$ as in the modular proof. For $z=iy$ one has
\[
  \psi/J=M(h)=2\int_0^1\frac{x^2}{4+(1-x^2)h}\,dx .
\]
This follows by putting $v=c/(a+b)$ and expanding $(\operatorname{atanh}(v)-v)/v^3$. It also holds at $z=2-1/w$ with $w=1/2+iy$ in the physical Laplace formula, since there $v$ is purely imaginary up to the continuation of the angle. Check whether the angle exceeds $\pi/2$ here. In the previous proof $U$ can be negative, so the branch cannot simply be suppressed. When $U<0$, the continuation has **larger** $M$ than this integral. That direction should suffice.

For $t>0$ put $H=h(it)$ and $D=c(it)^4/(4\pi(H+4))$. Try the seed
\[
 \Psi_t(z)=D\left[\psi+(H+4)\frac{\psi-M(H)J}{h-H}\right].
\]
The pole at $it$ cancels. On the imaginary axis the bracket divided by $J$ is the integral for $M(h)$ multiplied **inside** by $4x^2/(4+(1-x^2)H)$. This proves positivity. At the physical arguments $h\in[-4,0)$ and the same expression should have the correct sign even if $M(h)$ needs continuation. Check the sign of $J$ there as well.

At large $t$ define the usual three contour pieces to height one. Expand $1/(h-H)$ geometrically on these initial contours. Thus inversion follows term by term from polynomial multiples of the two seeds. The physical transform vanishes at all squared lengths $4,6,\ldots$. To raise the common endpoint on the reciprocal side detour just right of $it$. The left contour crosses one pole, with residue $1/(2\pi)$ from $\Psi_t(z+2)$. The contour expression is $4\sin^2(\pi s)\int_0^\infty\Psi_t(iy)e^{-\pi s y}\,dy-e^{-\pi t s}$. The factor follows from $h'=-\pi i(a+b)h$. Continue in $t$.

If the physical sign issue can be addressed, this gives a Gaussian plus an explicit signed modular function with zeros at all contact shells and nonnegative transform vanishing doubly at all reciprocal shells. Its physical sign would give an explicit cost for the positive bands, with a different value in each. Check the branch first.

04:22 UTC. Fix the issue by replacing **both** occurrences of $H+4$ by $H$ (the one in $D$ and the coefficient in the bracket). Then
\[
 \Psi_t=D\frac{h\psi-HM(H)J}{h-H}.
\]
On the imaginary axis the extra integrand factor is $4/(4+(1-x^2)H)$. On the physical axis $h=-4\sin^2\alpha$, and both $K$ and $K_J$ are positive. Their ratio $K/K_J=(1-\alpha\cot\alpha)/(2\sin^2\alpha)$ is at least $1/6$ over the whole range. This handles the branch globally. The predicted reciprocal mass is $4\pi D(H+2)=c(it)^2(a(it)^2+b(it)^2)$. The simple additional multiple of the earlier modular kernel costs only $O(e^{-2\pi t})$ at large $t$.

At physical height tending to infinity, $h=-256e^{-2\pi y}+O(e^{-4\pi y})$, so the new Laplace kernel tends to $4\pi D/H$. Thus the price at squared distance two vanishes and at zero equals $-4\pi D/H=-a(it)^2 b(it)^2$. The predicted identity for the Gaussian sum on Barnes–Wall is $\Theta_t=16a^2b^2+c^2(a^2+b^2)$. The leading coefficient of $e^{-2\pi t}$ is $4096+224=4320$, as it should be.
