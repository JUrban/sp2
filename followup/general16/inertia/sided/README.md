# Twenty-two gaps in squared frequency

**[Proof](sided.pdf)** · [Source](sided.tex) · [Plan](plan.md) · [Additional check](side.py) · [Check output](side.log)

For a packing of unit balls in dimension sixteen, consider the limiting diffraction on windows witnessing upper density. The sharp upper bound follows for some fixed positive $\epsilon$ if the squared frequencies avoid

$$
 \bigcup_{j=0}^7(j+\epsilon,j+1-\epsilon)
 \ \cup\
 \bigcup_{j=4}^{17}(2j+\epsilon,2j+1-\epsilon).
$$

All of $[9,10],[11,12],\ldots,[35,36]$ is allowed. Frequencies of squared length above 35 are unrestricted. This removes fourteen of the previous thirty-six gaps. The tolerance remains existential. The proof retains the pointwise inequality for arbitrary packings, now with the controlling Fourier multiplier supported strictly inside these 22 gaps. No general estimate of the required size on that error is known.

This uses the [stable radius-six result](../sparse/README.md), [two inward shifts](../frequency.pdf) and [boundary projection argument](../packets/README.md). Two changes make the arithmetic work. The sign of the cardinal test controls the intensity on the added bands once one has a lower estimate for its defining integral. For an incoming shift, the second moment of the angle **after** shifting makes the effect of this extra intensity small enough. In the proof about sparse defects the auxiliary frequency cover still works because the two displaced squared lengths occur symmetrically about an integer.

Run `python -ISB side.py | diff -u side.log -` here, in addition to the checks in the [preceding paper](../sparse/README.md). Only the standard library and the included files are required. The comparisons are rational. The analytic proofs, including all companion drafts, need mathematical review separately.
