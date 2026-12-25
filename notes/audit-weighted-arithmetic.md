# Independent audit of the weighted arithmetic

The exact interval replay accepted all 4,000 rows, covering dimensions 97 through 4096. I found no arithmetic discrepancy in the Jacobi root brackets, the envelope, or the density conversion. The numerical diagnostic uses the general Jacobi recurrence and product over the other zeros, with separate quadratures over the retained triangle and the full physical region. [Exact verifier](../weighted/verify.py) · [Independent numerical diagnostic](../weighted/numeric_audit.py)

- The general Jacobi tridiagonal matrix with parameters `(n−1)/2,(n−3)/2` simplifies to the diagonal and squared off-diagonal entries in `largest_root`. Positive leading minors before the final test make the negative final pivot at the left endpoint the unique negative pivot of `tI−J`. All pivots are positive at the right endpoint. The union of the endpoint enclosures therefore contains the largest zero.
- The Jacobi differential equation at the root and its first derivative give the two reciprocal root sums in the verifier. Normalizing the weight at the root gives the logarithmic derivative `L`. On the negative side, expanding the quadratic lower bound for the exponential gives `(1−z)² exp(2z) ≥ 1−3z²/2` for every nonnegative `z`. Multiplying these bounds and bounding the radial log curvature at `s` gives the coefficient `H`, including when the argument crosses another Jacobi zero. On the positive side the logarithmic tangent bound and `LcD < 2h` give the factor `E²`.
- For negative `g`, one has `x>v` and `−g ≤ E(x−v)`. The unmultiplied coefficient `Lc` on `g²` then gives the `LcE²(v−x)²` term. For nonnegative `g`, squaring `g ≤ v−x+Qy²` gives the three quadratic terms with the cross term bounded using `v−x ≤ D`. The cubic correction is needed only for negative `g`, so the common envelope can use `E³|x−v|³` even at `x=v`. The dependence of the envelope on `v` is convex.
- Integrating the `ab exp(−x)` measure in `y` gives exactly `x³ exp(−x)/6`. The conditional second and fourth moments of `y` are `x²/5` and `3x⁴/35`. The gamma moment formula in `moments` has the integer factors `(j+3)!/6`. The difference of the two cubic integrals is the integral of `|x−v|³`. Thus the archived check at the two `v` endpoints encloses the envelope for every intervening separation.
- The logarithmic radial weight has first integral `V_n R^n/n` and second integral `2V_n R^n/n²`. Their ratio in the density calculation explains the factor two, while enlarging the unweighted radius contributes `exp(−nD/(2(n−1)))`. The verified ratios compare each row to that row's specified Jacobi endpoint.

The independent quadratures at orders 80 and 120 agreed within the diagnostic's tolerance in dimensions 97, 256, 1024, and 4096, at `v=−D,0,D/2,D`. The full sign was negative throughout the samples. For `v=D`, the values were as follows.

| Dimension | Integral through `x=16` | Full integral | Integrated envelope |
| ---: | ---: | ---: | ---: |
| 97 | −0.232392711 | −0.232512323 | −0.000231538108 |
| 256 | −0.0669507982 | −0.0674454133 | −0.0000226571786 |
| 1024 | −0.0202585294 | −0.0211681503 | −0.000363735522 |
| 4096 | −0.00834433708 | −0.00944693954 | −0.000970521736 |

The exact replay supplies the uniform certificate. The quadrature values are floating-point diagnostics.
