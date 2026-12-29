# Short edges and the cost of deleting centers

[Eleven-page draft](cross.pdf) · [Source](cross.tex) · [Checker](audit.py) · [Weights](data.json) · [Search](search.py)

In a packing of unit balls in dimension 16, draw an edge if the **squared** distance lies below $R$. Give an edge of squared length $n$ weight
$$
   e^{-3(n-4)/2}(R-n)/(R-4).
$$
A contact has weight one. Pick one row.

| $R$ | $N$ | What suffices inside each component |
|---:|---:|:---|
| 5.125 | 3000 | Even squared distances, or the one-color interval rule |
| 5.3 | 3300 | Part of an integral lattice, or the two-color interval rule |
| 5.6 | 3800 | Interval rule, any number of colors |
| 6 | 4220 | Same |
| 6.125 | 4320 | Same |

For the [interval rule](../color.pdf), squared distances within a color belong to $[4m,4m+2]$ and between colors to $[4m+1,4m+3]$, for integers $m\ge1$ allowed to vary across pairs. All five tests give the sharp number density bound $1/16$. Components may use unrelated lattices, orientations, translations and occupancies. For [pieces of Barnes–Wall](../../../localcell/pieces/pieces.pdf) this lowers the sufficient squared separation from 6.8 to 5.125.

### Counting as an alternative to geometry

Theorem 2 permits deleting centers before enforcing the geometric rule. On a finite window, charge all ordered short pairs touching a deleted site or passing between different retained pieces. A budget of $N$ times the number of deleted centers suffices. For example, an average weighted degree at most $N$ on the whole window suffices by deleting everyone. For one-at-a-time removal it suffices to find a site with remaining weighted degree at most $N/2$ at each step.

An equivalent way to obtain a sufficient test uses the score
$$
   e(P)=\sum_{p\ne q\in P}\Phi_R(|p-q|^2)-N|P|.
$$
Only connected sets that score **strictly more than all their proper subsets** need to meet the geometric rule. Each must have average weighted degree above $N$ and minimum weighted degree above $N/2$. This formulation also has a local version. By Theorem 3, for some finite $T$ and positive $\epsilon$, it suffices to test such sets in each radius-$T$ ball with tolerance $\epsilon$ on squared distances. Choices in different balls need not agree. The localized proof includes a stability term. A deleted site deep in a recognizable patch would force exponential growth of the deleted set, which separation forbids. This is what allows changing the local test independently in different balls.

The constants in the local version are existential. The global inequalities use the numbers displayed. A denser packing would have to contain sets simultaneously exceeding the count threshold and failing the geometric rule by a definite amount. In the 4320 row the weight at six is positive. No claim of an improved kissing bound follows.

### Verification

The independent analytic inputs for Theorems 1 and 2 are the modular pairs of [the parity paper](../color.pdf). Theorem 3 further uses its stability argument and [the modular paper](../../../../solo16/modular.pdf). The same [five spectra](data.json) are used throughout.

```sh
python audit.py
python audit.py --strict
```

These require Python with python-flint, tested with 0.9.0. See the [ordinary](audit.log) and [second](strict.log) enclosures. Both use outward-rounded Arb arithmetic. The second uses higher precision, higher degrees and different intervals. Both runs use the same checker. The error proofs for continuum tests, quadratures and rays are in Sections 3 and 4.

The search only uses NumPy and SciPy. Here the following reproduces the JSON byte for byte. Numerical libraries may change the last digits and any new output needs its own check.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python search.py > trial.json
cmp trial.json data.json
```

[Research plan and design](plan.md). The general packing problem remains open.
