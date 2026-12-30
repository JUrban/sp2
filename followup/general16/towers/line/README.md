# Arbitrary heights, shifts and orientations in dimensions 15 and 16

[Seven-page proof](stacks.pdf) · [LaTeX source](stacks.tex) · [Sign estimate](sign.md) · [Initial plan](plan.md)

At minimum separation $\sqrt2$, partition the sites into isometric copies of $D_d$ in parallel hyperplanes in $\mathbb R^{d+1}$. Each copy can have its own orientation within the hyperplane, horizontal shift and real height. Multiple occurrences at the same height are allowed. **Entire copies are required.**

| Horizontal layer | Maximum layers per unit height | Sharp number density | Sharp center density |
|---|---:|---:|---:|
| $D_{14}$ | 16 | 8 | $2^{-9/2}$ |
| $D_{15}$ | 32 | 16 | $1/16$ |

This removes both the common-frame and near-grid assumptions from the [earlier result](../../../../sprint/a17/perturbations.md). A kernel with positive Fourier transform in height is averaged over one or two dual shells of each horizontal lattice. The intersection of any two rotated shells gives a positive semidefinite matrix when the phases of the offsets are included. The geometric sign estimate is elementary. A fractional-part inequality is useful near seven and eight half-odd coordinates.

At equality for a periodic multiset of heights, each level of a half-unit progression has the maximum multiplicity. On windows with limiting maximum rate, almost every fixed string of consecutive half-unit blocks approaches that pattern. In dimension 16 full stacks with that pattern repeat after four levels. The last step was already known for a [stack with all its levels full](../../../../sprint/a17/period4.md). The proof here recovers the requisite deep holes directly by the new kernel. The unrestricted packing problem remains open.

The proof can be read without any computation. An independent check of the polynomial identities, endpoint inequalities and examples uses the Python standard library.

```sh
python check.py | diff -u check.log -
```
