# Can we cover a whole interval?

December 31, 10:40 UTC. [The finite test](../joint) now covers all four positive Fourier pairs. Try to make it work for a diffuse spectrum over frequencies of length $1.51\pm0.14$. This would address the simplest escape, replacing each shell by several nearby ones.

* Interpolate plane waves in **length** at the 52 Chebyshev roots. Bound the total error in the original quadratic form against the absolute spatial moments using scalar sampling. This avoids factors from the number of frequencies. Repeat it with the sampling corrections, where the physical radius is at most $\sqrt{2}$.
* On the resulting grid evaluate every angular coefficient through degree 220 in balls. Omitted coefficients are charged by the scalar sampling bound. The same projection and products as for the six-frequency proof give the matrices on the whole interval in a product basis.
* Lift the six calibrated correction matrices to polynomial functions of the two radii. Remaining negative parts should be removed cheaply where the measure concentrates. Start with a low rank extension at each auxiliary degree, then round the weighted negative part and rigorously bound it using the sampling inequality degree by degree. Use the corrected constant mode to take a tangent.
* If the score remains good at the vertices, optimize for diffuse spectra. Check the role of the very large first clipping price. A selector equal to the first filter should remove this term throughout the central band.
