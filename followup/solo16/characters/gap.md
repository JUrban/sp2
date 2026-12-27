# A shorter gap by counting four shortest lines

**Theorem.** Suppose every nonzero vector in a 16-dimensional lattice has squared length four or at least $97/20$. Then the covolume is at least 16, with equality only for the Barnes–Wall lattice in the normalization of minimum squared length four.

This proof uses the notation, angular construction and Poisson summation in [Barnes–Wall optimality with a gap](../five/five.pdf). Here are all changes to that argument. The new numerical constants are in [joint.json](joint.json). They have the same scaling as in the paper. We replace the deletion lemma by the [character support lemma](support.md).

## Geometry

Use $g=4+\beta$ with $\beta=17/20$, $T=2-\beta/2$ and $h=T/2$. In the rational reduction fix the lengths at four and $g$. For a distinct pair of shortest lines the absolute inner product $t$ belongs to $[0,T]\cup\{2\}$. In the angular certificates L and H replace the argument of the Chebyshev polynomials in $U$ by $t/T$ and in $V$ by $(t-1)/(T-1)$. The sign jump is unchanged. Use record L for $1100\le n\le2020$ and H for $2021\le n\le2160$. Record K needs no change. Both angular arguments on the two-contact orbit stay inside the new range, and all odd terms in $V$ still cancel. The proof of the angular bound is unchanged. We use its formula
\[
  \sum^\ne (U(t)+V(t)c_{xy})\le n\sum_i b_i+n(n-1)\lambda .
\]

Use the output classes of Section 4. At $t=0$ and $t=2$ the same rules hold. For $0<t\le T$ write $a=x_i-y_i$, $b_i=x_i+y_i$ for the $m$ representations of the short output. Make a graph on these representations, joining $i,j$ precisely when $|b_i\cdot b_j|=2t$. The common-neighbor argument in that section still applies, since $4-2t>0$. Thus the degree of $i$ is exactly $c_{x_i y_i}$. For a nonedge the two additional outputs $(b_i\pm b_j)/2$ both have squared length at least $g$. It follows that
\[
 t\ge\beta,\qquad |b_i\cdot b_j|\le 2(t-\beta).
\]
Consequently the graph is complete at $t<\beta$, and $m=1$ at $t<\beta/2$ since an edge needs an additional squared length $4+2t$.

For any clique of size at least 16, the diagonal argument in the proof of the multiplicity bound in Section 4 gives $1+4/t$ an odd integer. For $t\ge\beta/2$ the only possibilities are $1/2,2/3,1$ (the check also allows $2/5$ for other choices of $\beta$). The Gram rank bound at the three values gives $m\le18,21,36$ respectively. For $\beta/2\le t<\beta$ elsewhere we have $m\le15$.

At $\beta\le t\le T$ the normalized vectors $b_i/|b_i|$ in dimension 15 have absolute products at most $T/(4+T)\le33/113$. The polynomial $s^2(s^2-(33/113)^2)$ gives $m\le160$ by the same calculation as in Section 4. The Gram trace inequality with the stronger bound for nonedges gives
\[
 c_*(t,m)=\frac{(m/15-1)(4+t)^2-(m-1)(t-\beta)^2}{\beta(2t-\beta)}
 \le\bar c .
\]
Here $\bar c$ is the average degree. At $t=1$ we use $\bar c\le m-1$. Elsewhere in this interval there is no clique of size 16. Turán's theorem bounds the edge count by that of the complete balanced 15-partite graph. In particular with $m=15q+d$, $0\le d<15$,
\[
 \bar c\le C_m=m-1-\frac{15q(q-1)+2qd}{m}.
\]

## Transfer identity

The new step is
\[
 \sum^\ne_{0<t\le T}(m-1-c_{xy})(t-4/3)=0 .
\]
For a fixed representation, each nonneighboring representation gives four distinct shortest lines with a signed zero sum. The signing is unique up to overall reversal, as a second signing would give a proper vanishing subsum, which is impossible on four distinct lines. The three partitions into two pairs give three outputs, one of squared length $8-2t$ and two of squared lengths $4+t\pm b_i\cdot b_j/2$. All three squared lengths are at least $g$, and their sum is 16. Thus all three are below eight. Each partition gives two representations of its short output, and they are nonadjacent since neither remaining output is shortest. Conversely all contributions from these four lines arise from these three partitions. Each partition contributes four times, from choosing which pair is the input and ordering it. The three corresponding absolute inner products sum to $(24-16)/2=4$, proving the identity.

## Coupled inequalities

For $0<t\le T$ the two records now satisfy
\[
 W(t)+R+\xi(t-4/3)(m-1-\bar c)\le U(t)+V(t)\bar c ,
\]
where $\xi$ is the coefficient recorded as xi and $W,R$ are as in Section 5 with the extended domain. For $t=0,2$ omit the extra term. Multiplication by $2m$ and summation over the classes with $0<t\le T$ cancels the new contributions by the transfer identity. Thus the same Poisson bound $A_*(n)$ holds. The tests give $A_0(0)<0$ and $A_0(1100)<0$ in record L, and the respective upper bounds for $A_*$ are below zero and 414. In record H, $\widehat f(0)>868000$. It suffices to check $A_*<424$ and $\widehat f(0)>424\cdot1264$.

We conclude $2021\le n\le2160$, $B+6000 Z<424000$ and $\operatorname{covol}(L)>79/5$, since $5/79-1/16=1/1264$. The character support lemma proves evenness. Sections 7 and 8 of the cited paper now give the theorem. The compactness argument of Section 9 also applies with the new cutoff.

## Reproducing the proof

In this directory run the following in a Python environment with python-flint, NumPy and SymPy, with a C++20 compiler available as c++.

~~~sh
python -B ../kissing/check.py
python -B angles.py
python -B radial.py
python -B verify.py
python -B ../even_check.py
python -B ../kissing/cross.py
python -B angles_cross.py
python -B radial_cross.py
python -B ../even_cross.py
~~~

In the simplex verification the three new cut-plane vertices are $(2-2h,h,h)$, $(1-h/2,1-h/2,h)$ and $(2/3,2/3,2/3)$. For the continuous test at fixed $m$ and noninteger $t\ge\beta$, the necessary inequality $c_*(t,m)\le C_m$ becomes a concave quadratic at most zero after clearing the denominator. One may discard any interval where this quadratic is positive at both ends. On the other intervals test the upper endpoint $C_m$ and either of the two lower bounds $0,c_*$, splitting near where they agree. Each lower bound is valid throughout, so the exact location of this split is immaterial. The separate integer test at one uses $m-1$ as upper endpoint. The remaining comparisons are exactly those of Appendix A with the new interval endpoints. The second verification uses boxes for the angles, local Taylor expansions with ball arithmetic for the compact radial ranges, Sturm tests on rays, and independent zonal calculations for the character lemma.
