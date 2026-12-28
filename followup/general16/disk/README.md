# Two populations in an opposite cap

[Four-page paper](disk.pdf) · [LaTeX](disk.tex) · [Initial plan](plan.md)

At one center of a packing with separation two assume squared distances below 11.40 among its contacts are 4, 6, 8 or 10. Let $v$ be one of the contact vectors. If at least 14 other contacts have product with $v$ in $[-2.95,-2.90]$, at most **230** can have product in $[-1.90,-1.875]$. The proof uses all fourteen chosen contacts simultaneously.

## Arithmetic

[Python integers](boxes.py) · [Output](boxes.log) · [Independent inverse matrix calculation](cross.py) · [Output](cross.log). The first uses only the standard library, the other uses SymPy and NetworkX. Run here with Python 3.10 or later and assertions enabled.

~~~sh
python -B boxes.py
python -B cross.py
~~~

Both enumerate all three possible Gram matrices for the high group. The first uses the formulas in Sections 2 and 3. The second explicitly inverts the three matrices and also checks the forbidden subgraphs. It uses the residue vector $D G^{-1}a\bmod D/2$ and the scalar $\mathbf1^\top D G^{-1}a$ in place of the small list of coordinate residues and weighted sum. These suffice since the class congruence uses $-a^\top DG^{-1}a'$ modulo $D/2$, and the scalar gives the weighted sum times three. One can group all words with a common data record. For any one summand in the class capacity the paired coordinates are fixed and the other positions only permute, so the residue vector and scalar are fixed. The graph orders and numbers of maximal cliques need not agree.

The first check subdivides a square of side one into four at each failure, the other uses rectangles with a rotated coordinate frame and splits along the longer edge. The scales are $10^8$ and $10^{11}$. Square roots use integer floors, adding one unit when rounding up. The two planar coefficients each have less than one unit of absolute rounding error, so their combined dot product error before rescaling is bounded by the largest sum of the two absolute box coordinates. Boxes lie within $[-1/2,1/2]^2$. Bounds on the weighted variance use different inequalities as described in Section 5. A discarded class has no possible members in the box. A retained singleton can be charged two when it represents a matched pair of incompatible classes. This explains the floor of two on the capacities for all feasible classes.

## Effect on the sampled relaxation

[Experiment](triples.py) · [Log](triples.log) · [Earlier numerical setup](../link/README.md). Independently of either proof script, run with NumPy, SciPy, python-flint, CVXPY and Clarabel.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B triples.py
~~~

For each direction in the sampled code of unpaired contacts let $h,l$ count the partners in the two ranges. Always $h\le16$. Indeed 17 high partners would have total product magnitude at least $17(2.9)$. The square of this exceeds four times $2(17)(18)-6$, so their Gram matrix has at most two missing units of product on unordered pairs. Two on one edge or two adjacent edges are excluded already on a 14-element subset by Lemma 2. Thus the missing entries would form a matching and the matrix would be positive definite of order 17. This exceeds dimension sixteen.

We imposed probabilities on $0\le h\le16$ and the first two moments of $l$ in each class, matching the first and second moments of the two counts from the pair and triple masses. The code includes conditional Cauchy–Schwarz and $l^2\le C l$ for a bound $C$ on $l$. The middle column below uses the relaxed bound 4320, the last column uses 230 for $h\ge14$. All values are illustrative floating point results on a sample of allowed angles. The objective and its offset are those of the original diagnostic. Positive values indicate room for violation in this relaxation.

| Cutoff and minimum | Original | Count moments | Also use the theorem |
|---|---:|---:|---:|
| 3.20 and 0 | 0.524619 | 0.523476 | 0.516134 |
| 3.32 and 19 | 0.459707 | 0.458350 | 0.454776 |
| 3.44 and 78 | 0.087181 | 0.084338 | 0.081525 |

In the middle row the final fit puts a mean 3.063 partners at product $-2.87$, just outside the restricted group. About 300 remain at $-1.875$. Although the per-direction theorem excludes the simultaneous large counts at one site, its effect on the sampled averages is small. A new density conclusion would require more constraints and a separate proof.
