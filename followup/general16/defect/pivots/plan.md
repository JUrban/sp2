# Can rounding a partial matrix retain the full bound on first discoveries?

December 29, 06:22 UTC. Try to make [the ordered inequality](../order/order.pdf) useful on less rigid portions of a packing. Each earlier entry in a witness column may have error $\epsilon$, and the first exception may be separated from an integer by $\eta$. Count only columns looking this way. Do not prescribe the other entries at all.

## Rightmost pivots

Round just the strict upper triangle. Process rows in order. Subtract earlier rows reduced to have rightmost pivot in the known suffix, largest pivot column first. Every new nonzero suffix gives a new pivot. Let $r$ be the number of such rows. The product of pivot magnitudes is an integer $\Delta$, bounded above by a volume estimate on a rank-$d$ matrix plus a perturbation.

Track the index in integer coordinates given by the active pivot columns. Deleting a pivot column never increases the determinant of the lattice on these coordinates. Introducing a pivot costs at most its pivot magnitude. Between events the index gain is an integer $k_i$. Thus $\Delta\ge \prod k_i$. For steps with $k_i<q$ and no pivot entering or leaving, keep the diagonal as an additional pivot. Its residual has magnitude at least $\eta/k_i$ if the first $q-1$ multiples of the diagonal stay at least $\eta$ from integers. Inserting all such diagonal pivots preserves the product formula for the augmented minor. Verify this including interlaced rows.

## What to check

If $b$ steps need diagonal pivots, $m$ steps in all, the two lower bounds for the old and augmented determinants are $q^{m-2r-b}$ and $q^{m-2r-b}\eta^b$. Compare both with singular value upper bounds using the original rank. At the putative first excluded length these large factors might cancel the usual determinant loss. Check the first size $65$ at $d=16$ and inner products bounded by four. Try to extend from arbitrary order to angular inequalities with a priced exceptional set. The longer-term question remains how to get an arithmetic restriction from density.
