# Two short shells around a site of the reciprocal grid

[Paper](mixed.pdf) · [TeX](mixed.tex) · [Small exact checks](check.py) · [Log](check.log)

Let $L$ be Barnes–Wall of minimum length two. Among points of $G=L^*$ chosen at pairwise distances at least two, let $m$ count those of squared length two and $n$ count those of squared length three.

* The maximum of $16m+n$ with all $n$ outer points in one coset of $L$ is **528**. The example uses eight inner and 400 outer points. Four inner points of each of two types yield 16 overlaps in the sets of excluded outer points. Two inner and 481 outer points already give 513.
* With no restrictions on the cosets one has $16m+n\le512$ for $m\ge30$. The [other paper](../star/README.md) handles $m=0$.
* A bound of 512 **on average** over the vacant sites of the reciprocal grid would suffice for the density problem there. The examples rule out a pointwise proof by this particular weight function.

Run `python -B check.py` in this directory with Python 3.10 or later. Only the standard library is needed. It checks all pair distances in the 16 examples, the determinant enumeration, several moment calculations, a rational inequality and the planar projections. The rest of the proof is by hand.
