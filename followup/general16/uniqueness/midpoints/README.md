# Centers and two sets of midpoints

[Proof](threefields.pdf) · [LaTeX](threefields.tex) · [Plan](plan.md) · [Scalar theorem](../fixed.pdf)

Take the three measures on centers, midpoints of pairs at distance two and midpoints of pairs at distance $\sqrt6$. Allow a matrix of real radial functions with positive semidefinite Fourier transform and entrywise nonpositive tail outside a common fixed ball. Even with the exact local interactions on Barnes–Wall, the resulting infimum strictly exceeds $1/16$ in number density.

The argument determines the span of the character columns on reciprocal shells and the sets of physical distances giving double zeros on the three diagonals. It does not cover arbitrary angular or long-range conditions.

The identities are proved in the paper. A separate [direct enumeration](characters.py) illustrates the physical differences and the character sums, with [stored output](characters.log).

~~~sh
python -B characters.py
~~~
