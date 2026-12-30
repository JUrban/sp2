# An averaged inequality for the outer part of the annulus

[Seven-page proof](flux.pdf) · [LaTeX source](flux.tex)

Work in dimension 16 with minimum distance two. Put $g=21/4$, $C=24576/5$ and $w(s)=G_C(\sqrt{s})$ on the first annulus $4\le s\le 6$. Use the [contact kernel](../../../defect/interpolate/full/even/quad/reverse/README.md). Write
\[
  R(s)=\frac{(x+4)^2 x(x^2-1)(x^2-4)}{46080},
   \quad x=4-s/2,\qquad \psi(s)=-R(s).
\]
Here $s$ denotes **squared** distance, including for all cutoffs. Let $S_p$ be the contacts of a site $p$, and $Y_p$ its neighbors at $g\le s<6$.

For any finite packing average over its centers $p$. For a periodic packing average over one period. The exact inequality is
\[
\begin{aligned}
 \operatorname{avg}\left[ |S_p|+\tfrac{27}{25}\sum_{y\in Y_p}w(|p-y|^2)\right]
 &\le4320+\operatorname{avg}\left[
 \sum_{\substack{u,v\in S_p,\ u\ne v\\t=|u-v|^2\notin[g,6)}}R(t)
 +\sum_{\substack{u\in S_p,\ y\in Y_p\\4<|u-y|^2<g}}\psi(|p-y|^2)\right].
\end{aligned}
\]
Contact pairs are ordered. Only chords $6<t<8$ and $10<t<12$ cost anything positive in the first sum. If the second sum vanishes and those positive terms are absent, this proves a sharp averaged bound for the displayed score. In particular the left side counts the radius of all eight deep classes in the single-star example. The example by itself gives no restriction on the right side at other sites. The Fourier inequality would still need control of the signed tail and the neighbors with $4<s<g$.

## Proof outline and certificate

In a single star one must also charge $t\in[g,6)$ in the first sum and allow $|u-y|^2=4$ in the second. These extra terms cancel on summation by exchanging $p$ and $u$. This cancellation is essential, as the [single-star counterexample](../annulus.py) shows.

For the single star use the unit directions. The positive kernel on contacts is the normalized zonal expansion of $R(8-8z)$, evaluated at the cosine $z$. Its value at one is one. Put $a(s)=(6-s)/(6-g)$ and $v(s)=(1,1-2a,(1-2a)^2)$. In each harmonic degree $k\le7$, extend the scalar coefficient $b_k$ to a matrix with first row $(b_k,c_k^\top/2)$ and lower right block $D_k$ of order three. For degrees 8 through 14 keep just the latter block. [Matrix file](matrix.txt) gives the common denominator, eight vectors $c_k$ and fifteen upper triangles of $D_k$ by rows.

Sum the resulting kernels on all ordered pairs, with first basis vector at a contact and lower-block vector $a(s)v(s)$ at a site of $Y_p$. In degree zero subtract 4320 copies of the first basis vector before computing the squared norm. Positivity gives
\[
  2|S_p|-4320+4320\sum_{y\in Y_p}a(s)c_0^\top v(s)
  \ \le\ \text{unshifted sum}.
\]
The two cross terms for a contact and $y$ sum to at most $\psi(s)$ when the opposite squared length is below $g$ and at most zero otherwise. The off-diagonal terms within $Y_p$ are negative. After subtracting the diagonal there, the last summand on the left retains at least $27w(s)/25$ per site. This gives the claim.

The two [integral](integrals.log) [checks](theta.log) require Python with python-flint and the existing [seed evaluator](../../../defect/interpolate/full/even/quad/reverse/pay/prices.py). The [algebraic check](certify.log) also uses NumPy for arrays of integers with arbitrary precision. Run without optimization.

~~~sh
python integrals.py
python integrals.py theta
python certify.py
~~~
## A second choice with a sharp density consequence

Take $g=16/3$ and replace $27/25$ by $201/200$. Replace the multiplier $(x+4)^2$ of the angular polynomial by $8(x+1)(x+12)/13$. In the first sum on the right, omit $t\ge14$ as well. This works by the opposite cap argument of the [shared-contact paper](../../../defect/interpolate/full/even/quad/reverse/pay/shared.pdf), with a changed multiplier. Now the only positive chords are in $(6,8)$ and $(12,14)$.

Consequently the sharp density upper bound holds if every squared separation lies in
\[
  \{4\}\ \cup\ [16/3,8]\ \cup\ [10,12]\ \cup\ [14,16]\ \cup\ \cdots
\]
and pairs of squared separation $6<s<8$ have at most
\[
   \frac{7\exp(3x-5x^2/12)}{5(1+x)(1+x/12)}
\]
common contacts, with $x=4-s/2$. This number always exceeds one. A corresponding weighted mean condition suffices. This result uses the contact kernel and no lattice optimality theorem. It leaves out close pairs, allows few shared contacts at certain separations, and still imposes infinitely many band conditions.

[Second matrices](second.txt) · [Verification](second.log) · [Caps](caps.py). Independent arithmetic by [integer interpolation](grid.py) on slightly larger boxes, with [first](grid.log) and [second](grid2.log) logs. The latter checker needs only the Python standard library. The table of bounds on the Laplace transform is common and still requires the separate integral checks.

~~~sh
python certify.py second
python -ISB grid.py
python -ISB grid.py second
python -ISB caps.py
~~~
