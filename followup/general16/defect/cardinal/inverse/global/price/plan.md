# Can a finite Fourier penalty make the free bound exact?

January 2, 10:23 UTC. This is now the main attempt. No separation or grid hypothesis, arbitrary nonnegative point masses.

Put $M=16F_1$ in the convention of the parity and probability papers, so $M(0)=1$ and $\int M=16$. Put $U(x)=\widehat M(x/\sqrt2)/16$. Then $U\ge0$, with double zeros exactly at squared lengths $4,6,\dots$, $U(0)=1$ and $\int U=16$. Use the signed cardinal function $C$ and write $c=45/128$, $P=C-(1-c)U$.

With background $\lambda=dx/16$, $\delta=\mu-\lambda$, put
$$
     F=P[\delta,\delta],\qquad S=U[\mu,\mu]-\sum b_x^2,\qquad Q=M[\delta,\delta].
$$
Both $S,Q$ are nonnegative. The signed endpoint excess at unit chemical normalization is exactly $F+(1-c)S$. The sign of $F$ alone fails on positive diffuse measures by the simple Fourier zeros. Try to prove the **uniform comparison**
$$
    |F|\le\epsilon S+T_\epsilon Q\quad\text{for every }\epsilon>0 .
$$
It would give sharp interactions with oscillatory tails for **all configurations**, including diffuse input. The open task would be to obtain a one-sided estimate with zero penalty at $\epsilon=1-c$. A genuinely positive cost for tiny $\epsilon$ seems inevitable, test small cosine perturbations of diffuse uniform mass.

## Mechanism

1. Measure the error by a slowly varying field $A$ equal to locally averaged $S$ plus the square root of the local Sobolev energies of $C*\delta$ and $U*\delta$. The latter are globally controlled by $Q$, using the simple zeros at integer squared frequencies and the exponential rates in the probability paper. Use polynomial tails of fixed high order. Negative and positive deviations at large local mass will be controlled by $U(0)>0$ and $U\ge0$.
2. Prove a **linear local error estimate** for the atoms of mass above one half. Near small $A$, the rest of the mass is $O(A)$ and the heavy masses are within $O(A)$ of one. Compactness gives a local match to an even reference. Blow up displacements by the largest local error after weighting by a polynomial tail. An unbounded ratio to $A$ gives a polynomial-growth field $u$ on one periodic reference with both convolution variations zero. Differentiating the $U$ variation at the sites gives a positive spring operator, with positive coefficients on all contacts. Its periodic symbol is invertible off the constant character by rigidity. This makes $u$ polynomial on the classes. Its highest term is common. On the nonzero reciprocal vectors with nonzero structure factor the simple zero of $\widehat C$ implies that the highest term is a Killing field. Subtract a rigid motion to contradict the normalization.
3. Decompose $F=\int (P*\delta)\,d\delta$ with a cutoff at small $A$ varying slowly in $\log A$. Outside, Cauchy and Young cost at most $\epsilon S+T_\epsilon Q$. Inside, discard the light mass in both slots. Move the cutoff between slots by the log estimate and rapid decay. Use a smooth partition of volume around the heavy sites to get a row per site. The row vanishes at every reference. Its derivative, rapidly decaying in the displacement and mass variables, kills rigid motions. The sum per period kills all affine-plus-periodic displacements and periodic mass changes by the special value of $c$.
4. Write this differential as a divergence of rapidly decreasing rows killing rigid motions, with only finitely many arrow types. Use period differences as in the signed localization paper. Telescope decreasing tails, peel off the part annihilating affine fields by using a fixed affine frame, and use finite linear algebra for the remaining rows. Apply the linear transfers on growing charts, controlling the omitted tails by $O(A^2)$ and changes of frame by rigid invariance. The divergence costs little because of the logarithmic cutoff. All other errors are $O(A^2)$ on the small region. The $S$ part can have arbitrarily small coefficient there.

The key risk is step 3. Expenses linear in displacement are not payable by $Q$ without exact cancellation. In particular a finite Taylor truncation in the displacement radius with a fixed small error will not suffice.
