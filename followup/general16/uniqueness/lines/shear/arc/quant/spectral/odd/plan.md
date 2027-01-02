# Can a formal fourth-order packing hide infinitesimal motion from the spectrum?

January 2 01:24 UTC. Try a proof of $Q_{200}\ll\mathcal E$ for $\rho\ge1/16$, at order four. A contradiction sequence has $\mathcal E=o(Q)$, $H\asymp Q$ and $Q\to0$. By [the spectral result](../spectral.pdf), the fourth power of the squared-distance error on each fixed ball is $o(Q)$ using the visible kernel, and the spectral error is $o(Q)$ against every Schwartz weight vanishing quadratically on the nonzero spectral shells. Tails of $d^2/Q$ and $\sigma^2 S/Q$ are polynomially bounded. Use a distribution limit for the signed errors that *retains their squares*. No assumptions of crystallinity of the limiting packing.

## 1. Conditional calculus

At one and two marks, for each fixed smooth Schwartz family write $C$ for the count as a functional of its test, $W=e^{\pi i |y|^2}$, $U$ Fourier multiplier $e^{2\pi i|\xi|^2}$, $R$ reflection. Write $D=d(y)C$. Work modulo $o(\sqrt Q)$ in integrated Hilbert norm. Then
$$
  CU=C,\quad CW=C+\pi iD,\quad DW=D,\qquad (WU)^2=R.
$$
Thus $DU=(CR-C)/(\pi i)-DR$. For the even and odd parts $D^+U=-D^+$, $D^-U=D^--2A$ with $A=(C-CR)/(2\pi i)$, $A W=A+D^-$ and $AU=A$. The spectrum of $A$ lives only on squared radii $2,3,\ldots$ without derivatives. In products with one small factor these identities pass to the limit divided by $Q$.

Define $B(dx,dy)$ as a weak limit of $d(x)d(y)\mathcal T(dx,dy)/Q$, with $\mathcal T$ the per-center triangle law including repetitions, and $\beta$ the corresponding limit of $d(x)^2\eta(dx)/Q$. By tightness $\beta\ne0$, it has polynomial growth, and it is the diagonal of $B$. The kernel $B$ is positive semidefinite. We want $B$ odd in $y$, to remove the half-integral frequencies and any even component at the zero frequency.

## 2. Tangent at the opposite point

At marks $0,x$, $M=M_x$ modulation by $x$ satisfies $C(M-I)^2=0$ at the same precision by polarization. Conjugate by $U$, taking real and imaginary parts on real tests. For $Tg(y)=g(y+2x)$ the real part gives $C(T-I)^2=0$. The imaginary part involves the first-order modulation errors $e_x(y)=(d(x)+d(y)-d(x-y))/2$, the scalar $d(x)$ and the same translated tests. Use a smooth test centered at $x$ and supported in a small ball. Its count is one initially and differs from one by $O(\sqrt Q)$ near $-x,-3x$. Test also with the displacement from $x$, obtaining $z_{-3}=2z_{-1}$ for first position moments of the two translated counts. The imaginary equation then implies $x\cdot z_{-1}=d(x)$ and hence $d(-x+z_{-1})=-d(x)$ to first order. Control the second power of displacement by the same real second difference with nonnegative test and positivity, or a finer cell cutoff. This should give $B(x,-x)=-\beta(x)$ as a signed measure along the indicated diagonal. Then PSD implies oddness at every point by partition into small sets and use of separation. Alternatively retain just enough to get oddness of the first factor in the covariance average.

## 3. Exclude an atom at zero

In the second variable write $b=B$, now odd, and $a=\lim d(x)A_y/Q$. Then $b(U-I)=-2a$, $a(W-I)=b$, $bW=b$, $aU=a$. In particular $\widehat b$ at frequency zero is harmonic derivatives of delta. Each $x$ is bounded on its given shell. We need the radial projection in $z=y-x$ to have no component at frequency zero.

The modulation $M_x$ fixes $b$ by integrality. Thus $\widehat b$ in the second variable is periodic under translation by $x$. Near frequency zero the multiplier $e^{2\pi i|\xi|^2}-1$ kills it, and at $\xi+x$ the square of that multiplier kills it. Since $|x|^2$ is even, $(x\cdot\xi)^2$ therefore kills it near zero. In the shift by $x$ only the term $x\cdot\xi$ can contribute to the radial projection by oddness. It is enough to kill degree **one**.

Pair $a,b$ with a degree-one zonal harmonic in the second variable times $e^{\pi i z |y|^2}$ against each fixed shell in $x$. At weight nine the two theta functions transform by the standard matrices for $T$ and $(1,0;-2,1)$. Their Wronskian is scalar modular of weight twenty. Its order at infinity in $q=e^{\pi iz}$ is at least eight, from physical separation for $a$ and $b$. At zero the order after applying $S$ is at least two because $a$ misses the origin and squared frequency one and $b$ has at worst a constant times a polynomial. The sum $8+2\cdot2>20/2$ kills the Wronskian by the [two-cusp lemma](../../../../shear.pdf). Irreducibility then kills both. Check signs of the Fourier action carefully.

## 4. Positive stationary covariance would have the wrong Fourier sign

Average the kernel $B$ over $|x|\le R$ and translate $y$ to $z=y-x$, normalizing by $\beta(B_R)$. Use polynomially growing $\beta$ to take Følner radii. The boundary change to also cutting $y$ is negligible by the inequality $2|d(x)d(y)|\le d(x)^2+d(y)^2$, reanchoring and the marked cell bounds. The limiting autocorrelation in $z$ is positive definite with mass one at zero. It has even squared distances starting at four. Its Fourier transform is positive, supported on squared radii $1,2,\ldots$ by the preceding steps. No derivatives survive positivity.

This is impossible. The radial theta series has weight eight at level two, constant term one, zero coefficient at squared radius two and zero Fourier constant term. This uniquely prescribes
$$
     \big(-E_8(z)+256E_8(2z)+480(\eta(z)\eta(2z))^8\big)/255.
$$
After inversion its coefficient of $q^2$ is $(-16\cdot61920+16\cdot480-8\cdot480)/(16\cdot255)$ **to recheck**. Directly, the numerator after inversion is $-E_8(z)+E_8(z/2)+30(\eta(z)\eta(z/2))^8$, giving $(-480+61920-240)/255=240$ at $q^2$ and $510/255=2$ at $q$. Recheck this sign urgently. The earlier rough value of $-15.88235$ appears to be a scaling error. Look for an independent contradiction using the guaranteed negative signs of other probes or the missing spectral sphere in the original problem.
