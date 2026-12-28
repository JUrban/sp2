# Testing the symmetric witness at four points

[Input and theorem at three points](../cyclic/README.md) · [Rational check](square.py)

The **direct product extension fails**. At a fixed contact the proposed second moment of one signed count is less than $-7855$. This only excludes this particular extension. Any new multiplier depending on a tetrahedron has to pass the test again.

## Product under test

Use the notation of [the paper](../cyclic/triples.pdf), with $a_1=2$ and $R=16/5$. Form a four-point density by multiplying the same six pair profiles and four triangle corrections. The pair profile for a length is the ratio of the radial measure $\lambda$ to $d r^{15}dr$, interpreted at atoms by the ordinary change of variables to lengths. Thus for an ordered contact at $0,2e$ the following rule specifies all the entries needed for this test.

A point $y$ with lengths $(a_j,a_k)$ from the two ends has axial coordinate $p=(4+a_j^2-a_k^2)/4$ and squared transverse radius $u=a_j^2-p^2$. Its class has conditional mass
\[
 h_{jk}=\frac{C m_j m_k u^{13/2}}{2d(a_j a_k)^{14}} W(2,a_j,a_k).
\]
This follows already from (3.1) in the paper. Assign the class a score $v_{jk}$ from the matrix
\[
 \begin{pmatrix}8&-5&-5\\-5&1&1\\-5&1&0\end{pmatrix}
\]
on the first three labels, zero elsewhere. Write $X$ for the sum of these scores over the other sites. For two such classes $(j,k)$ and $(l,n)$ write $(p,u),(b,s)$ for their axial data and set
\[
 t(r)=\frac{(p-b)^2+u+s-r^2}{2\sqrt{us}} .
\]
Each $t(a_i)$ and $t(R)$ lies strictly between $-1$ and $1$. For independent transverse directions the cosine has density $P(t)=c(1-t^2)^6$ on $[-1,1]$ normalized to integral one. To implement the product, insert the profile on the last edge of the tetrahedron. Mass at $a_i$ introduces both remaining triangle corrections and the Jacobian $a_i/\sqrt{us}$. On lengths at least $R$ only the uniform term remains. The predicted number of ordered distinct pairs of these types is therefore $h_{jk}h_{ln} B_{jk,ln}$ with
\[
 B_{jk,ln}=\int_{-1}^{t(R)}P(t)dt+
 \sum_{i=1}^7 \frac{m_i P(t(a_i))}{d a_i^{14}\sqrt{us}}
 W(a_j,a_l,a_i) W(a_k,a_n,a_i).
\]

## Contradiction

The first moment $\sum h_{jk} v_{jk}$ is in $(-1,0)$. Including diagonal terms, the proposed second moment
\[
 \sum h_{jk} v_{jk}^2
 +\sum_{jk,ln} v_{jk} v_{ln} h_{jk} h_{ln} B_{jk,ln}
\]
is below $-7855$. Nonnegativity is a single rank-one test for the kernel anchored at the two ends of the contact. It even fails without subtracting the square of the mean. Every comparison uses rational intervals. To see the cancellations, subtract $1/2$ from each integral. The remaining part is an odd polynomial in $t(R)$. Multiplication by $h_{jk}h_{ln}$ makes all these differences and all atom contributions rational multiples of $1/\pi^2$.

Run **python3 -IS square.py** from this directory. The code only needs the adjacent three-point certificate parser and its data.

## Next question

Can a nonnegative symmetric multiplier on six lengths restore simultaneous positivity at every kind of marked edge? This test has to use all distances. Early numerical experiments at a touching edge that retained only the contact neighbors of its two ends had positive margins once the long edge ranges were sufficiently resolved.
## A second failure outside the inner list

Allow arbitrary modifications at tetrahedra with all six edges below $3.2$. The [next test](outside.py) still excludes the product elsewhere. At a marked pair at distance $3.201$ use scores $-100,1,1$ on classes $(1,1),(1,5),(5,1)$, respectively, and zero otherwise. The first moment is in $(163,164)$, but the predicted variance is below $-155$.

The formulas are as above with the anchor length changed from $2$ to $3.201$, so the triangle factors involving both anchors are now one. Clip each cosine to $[-1,1]$ in the expression for $B$. The point masses vanish at the clipping endpoints. The exact check using **python3 -IS outside.py** imports the integer intervals of the [second three-point checker](../cyclic/plain.py).

A single axis length in the continuous part has zero mass. However the triangle inequalities for each of the three classes hold strictly at $3.201$, and all the displayed moment functions are continuous there. Thus the violation persists on an interval of positive measure for the anchor. Equivalently take a centered square with the term at one anchor equal to the negative of the conditional mean, then integrate over that interval.
