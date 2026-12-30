# Can angular terms change the function between shells?

04:46 UTC. For real positive Fourier functions it suffices to study even functions. By separation in spherical harmonics of degree $2j$ the nonconstant terms require radial uniqueness with the same shell data in dimension $d=16+4j$. Extend the [mixed proof](../mixed.pdf) by inserting $m(z)/m(w)$ into the seed, where
\[
 j=2r+e,\quad e=0,1,\qquad
 m=(ab)^r(a+b)^e.
\]
It has weight $2j$ for the index-three group. Residues gain the factor $(c_\gamma z+d_\gamma)^{-2j}$. Integrate on the imaginary axis. In the finite-contour argument send the paths to height two before turning so the poles of $1/m$ are avoided. Only the reconstruction identity is needed, with reciprocal expansion starting at squared radius $r+2$. The new coefficients need not be independently specifiable. For growth use $R=|h(z)|$ and $x=h(iy)$. When $1\le x\le C(1+R)$ the unsubtracted integral is of polynomial size even before restoring the terms, away from the pole, because $|D(z)m(z)|(1+x)^{r+1}$ is then bounded by a polynomial. At greater heights use the first $r+2$ terms of the Laurent expansion and a geometric tail.

The remaining function after imposing the two vanishing conditions must be proportional to the first physical basis candidate. Its Fourier side is the old sine-square integral with seed $2^e\psi/m$ times $64/\pi$. For $r>0$ the value at squared reciprocal radius $r+1$ is nonzero. For $r=0,e=1$ the dimension is twenty. The numerical inverse transform gave values at squared radii $2n$, $n\ge2$ of about $7.7622324(-1)^n e^{-\pi n}$. The contour explains them. After inversion compare the path from $1/2$ to $i\infty$ to the path from $-1/2$ translated right by one. The loop encloses just $w=(1+i)/2$. A pole in the left half, writing $z=-1/w=(-m+i)/N$, requires $0<m<2N$ and $m(2N-m)\le1$, forcing $m=N=1$. The pole is simple with nonzero residue since $a+b$ vanishes there before inversion but the logarithmic seed does not.

If correct, even complete directional freedom does not change the normalized function as long as all these spherical samples vanish. This would also clarify how any potential method with marks must differ from the scalar one.
