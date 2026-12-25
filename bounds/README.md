# Rescaling the nonzero features in the cyclic bound

[Table of strict upper bounds](results.csv) · [First pass](amplitude-replay.log) · [Refined calculations](nested-replay.log) · [Certificates](certificates)

These are unrestricted occupied-density upper bounds in dimensions 9–23 and 25–48. The comparator in every row is [Alexey Kravatskiy's contact-layer release][contact], including its strongest new bounds, at the commit pinned in [the plan](../notes/plan.md). We use that release for the angular data and the earlier code counts. The radial functions and amplitudes here were fitted anew. No assumption about optimality of the previous certificates enters the proof.

## Free amplitude

Use the cyclic three-point framework of [Cohn, de Laat and Salmon][CLS]. Let $r_0$ be minimum separation, $s=2\pi|x|^2$, $s_0=2\pi r_0^2$, $v=s/s_0$. Write $G_j$ for dimension-$n$ Gegenbauer polynomials normalized at one. Use the nonnegative profile $h(v)=\exp(-\phi(v-1))$ on the support $[1,1+R]$ and zero beyond, with the supplied convex polygonal $\phi$. A split knot defines short and long displacements. The harmonic blocks are
$$
 M_j=\begin{pmatrix}c_j&l_j\\l_j&d_j\end{pmatrix}\succeq0,\qquad c_0=1,\qquad B=\sum_j c_j .
$$
For the proportional model $l_j=w_jc_j,\ d_j=k^2c_j$. A single-shell input only uses the first row and column. Put $a_1=b_1=1$, $a_2=l_0$ and $b_2=\sum_j d_j/B$.

Given $C>0$ and **any positive amplitude** $t$, put $g(v)=t h(v)$. The rooted kernel for nonzero vectors of shell indices $i,i'$ is
$$
 K(x,y)=\frac{C}{B^2}g(v)g(v')\sum_j (M_j)_{ii'} G_j(\cos\angle(x,y)).
$$
Set $K(0,0)=C$, $K(0,x)=K(x,0)=-C a_i g(v)/B$. For each degree take Gram vectors of $M_j$, tensor with the unit spherical harmonic features from the addition theorem, and scale by $-\sqrt C\,g/B$. At zero use $\sqrt C$ times the first degree-zero Gram vector and zero in positive degrees. This realizes $K$ as a Gram kernel.

The change $t=1\to t>0$ multiplies the cyclic sum of the three distinct-centre terms by $t^2$. The full sign proof therefore survives without any extra inequality. For pairs the allowance changes to
$$
 -2K(0,x)-K(x,x)=\frac{C}{B}g(v)(2a_i-b_i g(v)).
$$
At contact the factor $t(2-t)=1-(t-1)^2$ gives a quadratic loss. On the first shell at $0<h<1$ the derivative with respect to $t$ at one is $2h(1-h)>0$. Small amplitudes above one can improve the radial objective. We test every candidate without assuming this heuristic succeeds.

## Continuous sign checks

The proof checker imports the existing [angular][compact], [mixed-shell][two] and [independent-block][contact] checks from the pinned input repository. All are run again. In brief, order a triangle's normalized squared sides as $T,TU,TW$, with $1\le U\le W$. If the last side is outside support, the only possible surviving cosine is at most $1/2$, where the relevant polynomials are nonpositive. Otherwise the three cosines in descending order of opposite side are
$$
 (1+U-W)/(2\sqrt U),\quad(1+W-U)/(2\sqrt W),\quad(U+W-1)/(2\sqrt{UW}).
$$
For one profile the cyclic terms after removing common positive factors have relative multipliers $1,h(TW)/h(TU),h(TW)/h(T)$. The latter two and their last-to-middle ratio decrease weakly with $T$ by convexity and monotonicity of $\phi$. When the middle term is negative and the last positive, factor out the middle multiplier and use the decreasing last-to-middle ratio while the bracket is positive. For a common polynomial it is increasing above $1/2$ and negative below, so this covers the necessary sign changes. The implementation uses interval values or derivative bounds on a subdivision of the closed domain. For mixed triangles the first term is negative and the two remaining terms are bounded together as in [the two-shell proof][two], using the least feasible scale and discarding a negative final term. The independent all-long block is verified directly up to its maximal cosine. The precise partition and sign tests are in the linked proofs.

Write $L_j$ for $L_j^{n/2-1}$ divided by its value at zero. Put $P=\sum p_j L_j$ and $H=\sum(-1)^j p_j L_j$. For the Fourier transform with phase $-2\pi i x\cdot y$, the transform of $e^{-s/2}P(s)$ is $e^{-s/2}H(s)$ in the frequency variable by the Laguerre generating function. Exact rational construction and certified root isolation prove positivity of $H$ on $[0,\infty)$ and negativity of $P$ on $[s_0(1+R),\infty)$. On the remaining closed pieces the checker proves
$$
 e^{-s_0v/2}P(s_0v)\le\frac C B g(v)(2a_i-b_i g(v))
 +\sum_k\frac{D_k}{N_k}{\bf1}_{[1,\tau_k)}(v),\qquad D_k\ge0.
$$
The piecewise derivative of the first term on the right is $-2C\phi' g(a_i-b_i g)/B$. Arb interval evaluation and midpoint bounds using this derivative prove the inequality, including both one-sided requirements at jumps. A failed subdivision or sign check rejects the candidate.

The original C11 verifier of [Kremer / Calistra Labs][BV] is compiled with contraction and fast math disabled and replays the [spherical inputs][contact] including [the earlier 37D inputs][nested]. For a certified inner-product cap $\sigma$, take $\tau=1/(2(1-\sigma))<2$. The cosine between neighbors at normalized squared distances $u,v\in[1,\tau)$ is at most $(u+v-1)/(2\sqrt{uv})$, increasing in both variables there and thus at most $\sigma$. Each integer code bound $N$ therefore bounds the number of such neighbors. In 9D we instead invoke the average bound 373 in [de Laat, de Oliveira Filho and Vallentin, Theorem 1.4 and Table 2][average], at the smaller cutoff $(1.003012)^2$. That published calculation is an external input.

## Summation and endpoints

For a periodic packing with number density $\rho$, average the displacement sum of $e^{-s/2}P(s)$ over a period, including the zero displacement. Poisson summation gives a lower bound $\rho H(0)$ since the nonzero frequencies have nonnegative weights. Add the nonnegative rooted sum of $K$ over ordered displacement pairs, including zero. Every unordered triple contributes twice its cyclic sum. Every displacement to one other centre is bounded by the count allowances. Only finitely many kernel terms occur per root. Thus
$$
 \rho H(0)\le P(0)+C+\sum_k D_k,\qquad
 \delta_n\le \frac{(s_0/8)^{n/2}}{\Gamma(1+n/2)}
            \frac{P(0)+C+\sum_k D_k}{H(0)}.
$$
This extends to arbitrary upper densities by repeating large cubical windows with a guard strip of fixed width, using the vanishing boundary fraction. All table endpoints strictly exceed the certified expressions and are strictly below their respective comparators.

## Reproduction

From the repository root with the supplied checkout and virtual environment, run **venv/bin/python bounds/verify.py --jobs 7**. A subset can be selected with positional dimensions. Verification requires Python with assertions enabled, python-flint 0.9.0, and a C11 compiler. The optimizer is unnecessary. The file **pilot.py** records the initial numerical sweep. The later trials used 1.0008 in dimension 25 and 1.002 in dimension 48. A search run is exploratory until it passes the full verifier.

[contact]: https://github.com/alexlegeartis/SpherePackings/tree/2c4de7105a1fe291f46628212d1147f56e9aba82/research/contact_layers_20261225
[compact]: https://github.com/alexlegeartis/SpherePackings/blob/2c4de7105a1fe291f46628212d1147f56e9aba82/research/compact_profiles_20261212/PROOF.md
[two]: https://github.com/alexlegeartis/SpherePackings/blob/2c4de7105a1fe291f46628212d1147f56e9aba82/research/two_shells_20261225/PROOF.md
[nested]: https://github.com/alexlegeartis/SpherePackings/blob/2c4de7105a1fe291f46628212d1147f56e9aba82/research/nested_counts_37_20261225/PROOF.md
[CLS]: https://arxiv.org/abs/2206.15373
[average]: https://arxiv.org/abs/1206.2608
[BV]: https://github.com/calistra-labs/calistra-math-proofs/tree/ed6b6ad2b93a44d1bd4b8960de01589a9558e0ce

## Additional counts

For selected dimensions the new certificates include an **extra** array. Each entry refers to our new cap file in [caps](caps), with the exact dyadic cap and integer upper bound verified by the independent C11 checker. All counts including earlier ones are sorted by radius before matching costs. The new matrices adapt the Calistra Labs inputs under their [MIT license](caps/LICENSE). Numerical discovery uses Kravatskiy's published seed transport, including its regularized updates of factored blocks and refinement of violated inequalities. The commands in **probes.py** and **second_wave.py** record the new parameters. The input checkout under external/calistra-labs_calistra-math-proofs supplies the original seed files.

**build_caps.py** runs the unmodified C11 checker and parses its proven integer endpoint. **refit.py** solves the augmented radial problem. **promote.py** picks a candidate passing its continuous angular and radial checks. Only **verify.py** verifies the complete combined proof, including all spherical bounds, for the current witnesses.
