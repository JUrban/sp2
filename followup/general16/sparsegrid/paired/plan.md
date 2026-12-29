# Can a single translation force four-step periods to reduce?

December 29, around 00:43 UTC

Write $C$ for the extended Hamming code on the sixteen binary four-bit indices. Take arbitrary classes in $H/4\mathbb Z^{16}$ for $H$ its integer lifts, with squared separation eight. The target is $2^{20}$ out of $2^{27}$ classes. This formulation allows every parity word of $C$ and every possible contact of the [contact criterion](../flow/faces/README.md). It requires the four-step periods. Compare the [conditional result on the whole four-step grid](../../quarter/README.md).

1. Group sites by their parity support and their positions equal to two, modulo affine maps of the indices. Use all choices of signs on the odd positions. The numerical Fourier test on the 130 orbits falls short. Check the obstruction exactly.
2. Apply the [partner method](../partners/README.md), distinguishing centers by whether they have a partner at the global translation by two in all coordinates. This time the cone program looks sharp and penalizes singleton sites even with a small positive coefficient. The singular modes for the paired entry are simple enough to impose in advance. A candidate rational table has passed in the search basis.
3. Rebuild the table of transforms from scratch and verify the matrices, preferably twice. Check equality by comparing all odd squared distances in unit ball coordinates to forbidden separation six before scaling. Test whether a quantitative penalty on such pairs follows by adding a small multiple of the comparison. Look for an elementary proof via a much smaller table.
4. If successful, move outwards to the union with the half-integer grid. Try to make the partner mechanism survive on a larger period cell. Keep in mind that even unrestricted occupation of the reciprocal grid assumes a discrete place for every center. It would leave the ambient Euclidean problem open.
