# Which other moment matrices inherit a spectral bound?

[The single cubic inequality](../frame.md) · [Numerical test](lift.py) · [Search driver](higher.py)

For a contact configuration as in the cubic inequality, let $Y_m$
be unit harmonic evaluation vectors, so that
$Y_m(x_i)^\top Y_m(x_j)=P_m(t_{ij})$. Their dimension is
$d_m=\binom{15+m}m-\binom{13+m}{m-2}$ where the second term
vanishes for $m<2$. Write $a_m$ for the ten positive coefficients
in $f=\sum_{m=0}^9a_mP_m$ of the earlier proof. For any integer
$h\ge0$, let
$$
 D_m=\sum_i Y_m(x_i)Y_h(x_i)^\top-\delta_{mh}\frac n{d_h} I .
$$
Use the second term only when $m=h$. Define
$$
 S_m=\|D_m\|_F^2,\qquad
 R_{m\ell}=\sum_k (D_m^\top Y_m(x_k))^\top (D_\ell^\top Y_\ell(x_k)).
$$

**Claim.** For $0\le m,\ell\le9$ we have
$$
 R\preceq16728\operatorname{diag}(S_m/a_m),\qquad R_{11}\le776 S_1.
$$
Both are linear tests on the four-center data for each $h$, also
valid for averages with arbitrary nonnegative weights. The second
at $h=1$ gives the earlier inequality.

**Proof.** Write $F_{ij}=f(t_{ij})$, so that $F\succeq0$ and its
off-diagonal entries are nonpositive. For any real vector $v$,
$$
 v^\top Fv\le2 f(1) \|v\|^2-|v|^\top F |v|\le16728\|v\|^2,
$$
where the absolute value is taken coordinate by coordinate. Let
$Y$ be the matrix with columns formed by stacking the ten vectors
$\sqrt{a_m}Y_m(x_i)$ at site $i$. Thus $Y^\top Y=F$. Stack the
matrices $c_m D_m/\sqrt{a_m}$ to get $Z$. Then
$c^\top R c=\|Y^\top Z\|_F^2\le16728\|Z\|_F^2$. Keeping degree one
alone and applying the earlier bound on $A$ gives the second test.
The two matrices use only sums over at most three contact directions,
since
$$
 S_m=\sum_{i,j}\left[P_m(t_{ij})P_h(t_{ij})-\delta_{mh}/d_h\right],
\quad
 D_m^\top Y_m(x_k)=\sum_i\left[P_m(t_{ik})Y_h(x_i)
       -\delta_{mh}Y_h(x_k)/d_h\right].
$$
All indices include repetitions.

## Numerical triage

The driver uses $h=0,\ldots,5$, the same sampling as in the
[earlier search](../repair.py), and the previous contact bound to
impose $0\le\langle n L_m\rangle\le6999\langle L_m\rangle$ for
$L_m=\|\sum_iY_m(x_i)\|^2$, $0\le m\le12$.
Run `bash search.sh` to repeat. It uses small positive solver margins.
The right column is a numerical observation with no rigorous claim
about feasibility or optimality.

| Objective | Earlier sampled with cubic | Sampled with matrices |
|:---|---:|---:|
| Contacts | 6443.5 | [6443.0](liftcontact.log) |
| Second shell at least 61440, maximize contacts | 6243.4 | [6243.1](liftsecond.log) |
| Weighted ratio | 1.348001 | [1.347889](liftweighted.log) |
| Minimum ratio | 1.08459 | [1.08436](liftbalanced.log) |

The solver flagged the last fit for accuracy. All comparisons have a
small effect in this test. Only the [previously checked arrays](../adjusted/)
with the two scalar inequalities have all-degree certificates here.
