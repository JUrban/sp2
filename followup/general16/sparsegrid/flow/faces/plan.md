# Which contacts obstruct sharpness?

29 December, 00:24 UTC. Keep the integer normalization of [the 928-class proof](../flow.pdf). The full ambient lattice here consists of integral vectors with even coordinate sum and zero index sum modulo two.

## How to reach 1152 classes

A numerical fit tried changing the nonnegative weights on the 3840 parity classes of test sites. The object was to give one extra word enough total weight while still supporting all 928 classes. This led to a much simpler choice. Fix a direction $s\ne0$ in $\mathbb F_2^4$ and keep only pairs with difference $s$. For every weight-six support of zero sum, its fifteen pair differences are all distinct. For each of the 35 plane directions of a missing class, every nonzero vector in that direction appears twice as a pair difference in each of four nearest planes. Thus one may add all $7\cdot32=224$ classes for the seven plane directions containing $s$. At a test site, all pairs of index sum $s$ can be used simultaneously. Even a single center in a pair leaves room for at most eight signed four-sets, by a simplex bound.

## Go past fixed parity classes

Split the sixteen indices into the eight pairs in direction $s$. Write $f_x$ for the eight sums of paired bits of the parity word of $x$. This is an affine function. A test site $z$ has constant $f_z$ and index sum $s$. A center with constant $f_x$ sends half a unit to 32 test sites at squared distance two. Each other center sends $1/16$ to 256 test sites at squared distance four. The local load bound of one would prove the conjecture within this entire lattice. It is false. Instead study exactly when the bound can fail.

The four-sets on sixteen indices of sum $s$ choose one element of each pair over an affine plane of four positions in the quotient. A heavy site needs two complementary planes. The number sixteen still works if one of each complementary pair of planes is missing. There are four choices up to symmetry. The case with a missing position is the previous graph, the case with a common position is immediate, and the two other cases passed preliminary graph searches. Check them twice. Two complementary planes at the same site give a contact of the packing. It has a special sign parity. This permits charging excess to contacts and using a local condition on the contacts only. For each choice of $s$ also allow the test sites in any one of eight possible classes for $f_z$ modulo constants, by translating first.

The next issue is whether an excess at one site forces a nearby deficit. Multiple complementary pairs may give much stronger numerical estimates than the first cost per pair. Saturation on the individual graph tests would not be enough without checking that the statistics persist across sites.
