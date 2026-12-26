# Sphere packing in dimension 16

The best upper bound obtained in this directory for **arbitrary packings** is
\[
  \Delta_{16} < 0.022648844545489 .
\]
Barnes–Wall gives $\pi^8/(8!\,16)=0.01470816439743\ldots$. The gap is open. We also obtain sharp results for several classes of packings. They use different hypotheses. All results are research drafts open for independent review.

## Sharp results

* **[Modular Fourier proof and finite intervals](modular.pdf)** · [Source](modular.tex). For unit balls the Barnes–Wall answer is sharp for arbitrary packings if every squared distance is in $[4,6],[8,10],[12,14],\ldots$. The paper shows that excluding just finitely many of the gaps, each shortened a little at both ends, suffices. It gives existence of the number and shrinkage of these gaps. It also classifies periodic equality and proves stability. This proof uses a function built from the logarithm of the elliptic modular lambda function and has no computational steps. The [Fourier construction](theta.md) and [localization argument](finite-bands.md) are also available as notes. A [numerical diagnostic](theta_check.py) compares both Laplace formulas with direct order-seven Hankel quadrature in [this log](theta_check.log).

* [Lattices through squared length seven](seven.md). For unit balls the Barnes–Wall lattice is uniquely optimal among lattices whose nonzero squared lengths at most 7 are 4 or 6. This strengthens the [earlier cutoff at 8](lattice-gaps.md). The proof shows the contacts must generate any competing lattice. A [45th degree polynomial](contact.json) also forces mean contact count above 4287 in a periodic packing with squared distances 4 or at least 6 and number density at least $1/16$.
* [Standalone proof, including the integer certificate](sharp16.pdf) · [LaTeX source](sharp16.tex) · [Python checker](certificate16.py). For balls of radius one, suppose every pair of centers within distance 2000 has squared distance within $\epsilon$ of an even integer, for a sufficiently small fixed $\epsilon>0$. The draft proves exact Barnes–Wall optimality under that hypothesis. It classifies the periodic cases of equality, gives a nonlattice example and bounds average local error in terms of the density loss. Sections 2–3 suffice for the case of exact even squared distances at every range. The tolerance in the local theorem is existential. The argument does not show that an unrestricted optimizer satisfies any such condition.
* [Layers with vacancies](fibers.md). Above each base position in an orthogonal $8+8$ decomposition take a subset of a translated and rotated $E_8$. In the minimum-distance-$\sqrt2$ normalization, the bound is sharp if each layer retains more than $6/7$ of its template. The note gives lower thresholds under additional hypotheses on the relative orientations.

The two-point Fourier method alone has a [known obstruction](https://arxiv.org/abs/1909.04772) to unrestricted sharpness in dimension 16. In the first result a Poisson inequality on the generated lattice is combined with a local bound of 32 on the number of occupied root neighbors. Equality in the latter uses the Gram rank argument. In particular a pair can have inner product $-1$ before unit normalization. An earlier argument claiming only orthogonal or antipodal pairs was corrected in revision `bffe19d`.

To check the arithmetic from this directory run the following commands. The first uses only the Python 3.8+ standard library. The second uses SymPy to verify the Fourier lemma independently by a Laguerre recurrence and Sturm counts. The rest of the proof calls for mathematical review.

~~~sh
python -B certificate16.py
python -B even_cross.py --paper
pdflatex -halt-on-error sharp16.tex
pdflatex -halt-on-error sharp16.tex
~~~

[even.md](even.md), [equality.md](equality.md), [perfect-rigidity.md](perfect-rigidity.md), [local-stress.md](local-stress.md), [localize.md](localize.md), [tolerance.md](tolerance.md) and [finite-tolerance.md](finite-tolerance.md) record intermediate arguments. The PDF brings the arguments together and supersedes these notes. Its smaller integer coefficients come from rounding the original [degree-57 witness](even.json) after division by $2^{54}$.

## Unrestricted upper bounds

The [previous work](../d16/README.md) includes the supplied Opus data, credits, and the proof up to 0.022860998147921. Each file below gives an upper bound on the occupied volume fraction. The improvement from that starting point to the last row is about 0.928 percent.

| Change | Strict upper bound | Certificate |
|---|---:|---|
| Charge angular excess to the distant edge | 0.022840619899835 | [mid](mid.json) |
| Count an additional layer of neighbors | 0.022818349799942 | [layers](layers.json) |
| Shift the projected Gram vector | 0.022779015372612 | [vectors](vectors.json) |
| Pool the charges and project common centers | 0.022714689858780 | [projected](projected.json) |
| Fit angular and radial coefficients jointly | 0.022671545777038 | [flexible](flexible.json) |
| Use distance-dependent diagonal terms | 0.022664149950053 | [sliced](sliced.json) |
| Enlarge the angular search | 0.022660121925135 | [pooled](pooled.json) |
| Add new degree 20 and 21 kernels | 0.022656669686977 | [rerun](rerun.json) |
| Refine the kernel selection and guard | 0.022648844545489 | [rerun2](rerun2.json) |

Read the argument in this order.

1. [Local three-point inequality and common-neighbor charges](common-neighbors.md)
2. [Mixed layers](layers.md) and [Gram vector shift](vector.md)
3. [Pooled prices and projection](projected.md)
4. [Bands for the product of adjacent squared lengths](bands.md)

### Replay

Start in the repository root with Python, python-flint, C11 and C++20 compilers. Use assertions. Extracting the pinned inputs is needed only once.

~~~sh
unzip -nq deliverables/replay-inputs.zip
sha256sum --quiet -c deliverables/INPUTS.sha256
cd followup/solo16
python -B check_mid.py rerun2.json
python -B cross_mid.py rerun2.json
~~~

The [primary replay](rerun2-primary.log) and [second implementation](rerun2-independent.log) use distinct polynomial and angular checks. They use the same mathematical reduction. The search data and optimization software are unnecessary for verification. The density proof here uses minimum center distance one, so a ball has radius one half.

### Discovery code

[exchange.py](exchange.py) searches projected Gram matrices by successively adding angular constraints. [refine_gram.py](refine_gram.py) improves sign margins before rational export, with a Cartesian search for peaks in [cartesian.py](cartesian.py). [fit_kernel.py](fit_kernel.py) refits the pair coefficients and [fit_layer.py](fit_layer.py) adds harmonic extensions. [make_pool.py](make_pool.py) combines candidate records. [fit_bands.py](fit_bands.py) extends [flex.py](flex.py) and [joint.py](joint.py) to optimize a radial function together with the angular coefficients and the prices. Floating-point results are proposals until both replays pass.
