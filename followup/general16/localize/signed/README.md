# A signed local test for arbitrary 16-dimensional packings

[Research draft](signed.pdf) · [LaTeX](signed.tex) · [Working notes](plan.md)

The inequality of Theorem 1 applies to arbitrary packings, including any finite pieces, with no saturation or arithmetic assumption. **The density bound that follows still has a hypothesis.** Its positive tolerance and finite range are existential. It does not improve the unrestricted numerical upper bound.

* Use unit balls and the normalized [band kernel](../../../solo16/modular.pdf) $k$ with $k(0)=1$. At a center, sum $16k$ over the other centers to get $H$. This retains negative pairs as well as positive ones. The full test also credits a chosen fraction below one of a nonnegative field score $Q$.
* It suffices that $H$ minus this credit be at most a fixed **positive** number at every center. The same holds for all sufficiently long finite truncations. The score can first be averaged over neighbors with symmetric weights. This allows some individual centers to exceed the limit. Equation (1.3) gives a second way to trade excesses for local mismatch. Periodic equality with no excess forces the earlier reference list.
* Lemma 3 proves that $Q=0$ at every site by itself recognizes the references, without any condition on physical distances. Divide the transform of the [visible-frequency kernel](../../visible/visible.pdf) by the signed Fourier root on compact frequency sets. This works for distributions.
* Lemma 4 extends the [finite-window argument for dimensions 8 and 24](../window.pdf) to the finite family of periodic equality models. Lemma 5 permits arbitrary prescribed edge values on those models with the right divergence. The logarithmic interpolation in Section 6 needs this freedom. The tail argument in Section 7 avoids comparing the threshold to the original truncation error.
* In Section 9 any periodic packing with density at least the target has a fixed fraction of its mismatch at sites with a definite local deviation. Those sites may have arbitrarily small frequency as far as this argument goes.

## Checks for review

1. The proof uses the kernel, classification and global infinitesimal rigidity of the band paper along with its positive stress. These inputs are research drafts. The distributional step here uses the exact zero set and multiplicities of both transforms.
2. On regions more than $a$ away from every center, the unused part of the partition can absorb the linear field error in (5.3). Adding centers to saturate the packing could spoil the signed hypothesis.
3. In (6.2) the same extra transfer has to be added to both estimates. The edge weight in the interpolated transfer uses a maximum. An error term then occurs only when the other site has smaller mismatch.
4. The nonlinear average in Corollary 6 acts **before** the positive part. Dilation by squared factor $1+\epsilon$ changes $H$ by $-128\epsilon$ to first order per site. Every subset of a reference has $H_J=0$. Neither test disposes of general defects.

For compilation run pdfLaTeX twice on the source. It uses standard packages with no figures or numerical inputs.
