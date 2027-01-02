# Finite tests with positive tolerances

[Main draft, eight pages](thin/thick/thick.pdf) · [LaTeX](thin/thick/thick.tex) · [Change of approach](thin/thick/plan.md)

**A general transfer result.** Fix closed symmetric sets of allowed displacements $D$ and frequencies $H$, both containing zero. Suppose every actual packing satisfying $P-P\subseteq D$ and $\operatorname{supp}\widehat\mu_P\subseteq H$ that has even one non-even squared distance has lower center density strictly below $1/16$. The loss may depend on the packing. Then for some $R,\epsilon,c,C>0$ the inequality
$$
 16\rho-1+c\,m(\text{local discrepancy})\le C\big[
   \gamma\{|x|\le R,\ \operatorname{dist}(x,D)\ge\epsilon\}
   +\widehat\gamma\{|h|\le R,\ \operatorname{dist}(h,H)\ge\epsilon\}
 \big]
$$
holds on all stationary packing data through some finite order. Here $\gamma$ is the ordinary pair measure per unit volume. Local discrepancy compares the neighborhood of a site with the finite family of periodic even optima up to isometry. The inequality includes a penalty for the mean discrepancy per unit volume. It requires positive squares of unmarked counts up to a sufficiently high degree. All constants, including the order, are existential.

**Application.** The [arithmetic separation theorem](../mixture.pdf) gives the hypothesis with the two sets specified by
$$
  |x|^2\in2\mathbb Z\cup(4/3)\mathbb Z,\qquad
  |h|^2\in\mathbb Z\cup(3/4)\mathbb Z .
$$
Thus fixed positive tolerances on finite balls in both variables suffice to prove exact sharpness. With zero penalty, stationary equality is supported on the known references. The tolerances are measured in distance to each set. On bounded balls one can use positive tolerances in squared length as well. This does not imply the conjecture without any support conditions. The [four-site proof](../swap/README.md) applies with zero width and all radii.

## Three routes and their dependencies

| Proof | What it provides | Main input |
|---|---|---|
| [Weighting by density](tilt.pdf) · [Source](tilt.tex) · [Plan](plan.md) | Six-site estimate including a charge for the low-frequency variance. Sharp at six sites if the finite union restrictions hold and the zero-frequency variance is zero. At higher finite order a gap around zero suffices even with variance. | [Four-site split and penalty](../swap/trio/trace/split/sharp/README.md), [finite quadratic comparison](../../../lines/shear/arc/quant/finite/README.md). |
| [Thinning](thin/thin.pdf) · [Source](thin/thin.tex) · [Plan](thin/plan.md) | At a finite level the squared errors on fixed balls relative to the union control the full weighted squared departure from Barnes–Wall above the target. No spectral gap. | The preceding proof and the [signed quadratic estimate](../../../lines/shear/arc/quant/README.md). |
| [Local volume and measures](thin/thick/thick.pdf) · [Source](thin/thick/thick.tex) | Any closed supports as in the main statement above. Positive tolerances and linear stability at finite order. No uniformity of the strict gap. | [Signed volume estimate](../../../../localize/signed/README.md), [relative measure argument](../../../../localize/signed/relative/README.md), and for this application the [theorem for actual packings](../README.md). Independent of the two previous routes. |

The first two drafts use separation $\sqrt3$. The third uses two. All three are analytic research drafts requiring independent review.

## Main proof to check

1. **Pages 2–3.** Start with a transfer that has the correct sign whenever all distances are even, and in an open neighborhood of the references. Normalize by a positive sum of discrepancies on increasing windows. Separate from the open positive cone on the exact class of actual packings. Allow ever larger clipped cells in the separation.
2. **Pages 3–5.** The resulting balanced measure may have infinite mass. Translate it over the whole Voronoi cell. The field in Section 4 assigns the constant one to previously unassigned space. It is absolutely integrable even without a covering assumption. Its ball averages equal one minus sixteen times the center density up to a surface term. A maximal inequality partitions the measure into finite invariant pieces where the lower density hypothesis gives strict positivity.
3. **Pages 5–7.** The resulting local volume inequality has an open margin off the references. Compactness gives a finite list of Fourier tests on the remaining roots. Bound the error of truncating each test by a constant times the probability of the local event, using exact local laws also on disconnected regions. This avoids an absolute error that could obscure very rare defects.
4. **For the thinning proof**, check the order of the limits. First take increasing moment orders with a fixed polynomial probability of retention. Only then approximate a step function at a non-atom of a variance-weighted limiting measure. The signed density comparison in that proof cannot be replaced by an estimate with an unknown multiple of the density deficit.
