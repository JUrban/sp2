# Can we interpolate on every separated set?

January 2, 08:06 UTC. Return to the unrestricted problem. The [signed cardinal field](../README.md) has $C(0)=1$ and nonpositive interactions on every packing of minimum separation two. Consider the matrix $C_P=(C(x-y))_{x,y\in P}$. If $I-C_P$ has norm bounded below one we can adjust the amplitudes canonically to make the value at every center exactly one. This may offer a way to separate interpolation from the unresolved sharp sign.

* First test the absolute row sum. Using ordinary spherical linear programming and cumulative layer counts suggests a bound near 0.75. Try a simultaneous angular estimate across radii, with the radial degrees kept small for reliable verification. A bound under 0.5 would give a particularly simple inverse.
* What matters for density? The normalizing weights are at least one, so testing whether the interpolant can have spatial mean above one is sufficient. Compare a minimal failure with the known first-variation tests and with other energy identities. The mean condition could fail in real examples of density below the target, so test before relying on it.
* Check the difference between positivity of the original Gram matrix on every packing and positivity of its interpolation residual after sampling on a full reference. The latter is a much stronger condition, still open.
