# Can we eliminate the extra clique conditions?

The [occupied position argument](../torus/proof.md) looks strongest when the vertical multiset is supported on a copy of $E_8/\sqrt2$. It gives the sum of an explicit local square and three positive terms. Changing the normalization gives the spectral bound $-2n$ on the roots of any simple component of rank $n$. Therefore $16I+A$ works for the unit step operator on $M=U/\sqrt2$ for **any** even integral $U$ of rank eight.

To use the same local inequality on every such grid without side tests, we need
$$
      c(16+|\Phi|)\ge 256,\qquad c=\operatorname{covol}(U).
$$
Here $\Phi$ counts the roots of $U$. The constant vector on the grid explains the normalization. The root-free case is the eight-dimensional sphere packing theorem. The equality patterns at the other end are $E_8,D_8,D_4^2$ and $A_1^8$ with the one possible proper glue. A first exact screening of smaller ranks succeeded. Check it with two independent reductions.

If correct, for nonnegative weights $m$ on integer squared distances in dimension eight we get the sharp estimate
$$
 \frac{\sum m(x)(m(x)+\frac1{16}\sum_{|y-x|=1}m(y))}{\sum m(x)}
 \ \ge\ \text{number density weighted by }m
$$
in the limit over density-realizing windows. A local upper bound on this expression therefore suffices. There is no ban on triples and no assumption on the attainable multiplicities. This is the vertical input for the period result. A pointwise upper bound on the same local expression for arbitrary horizontal periods is still a separate problem.
