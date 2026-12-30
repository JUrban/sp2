# How costly is it to move the angle clusters?

**Exploratory.** Run `bash run.sh` in the repository with NumPy, SciPy and a compiler with OpenMP. See the [output](trial.log). A new angular inequality cutting off a tentative distribution is useful only if it still matters after allowing the distribution to change. Here is a local sensitivity test. None of the four rows indicates a substantial gain. No global maximum or minimum is claimed.

| Extra tests | Decrease in predicted maximum | Decrease including quadratic penalty |
|:---|---:|---:|
| Dispersion in the group at $-0.625$ | 0.008 | 0.006 |
| Mean direction in six groups | 0.306 | 0.170 |
| Harmonic matrices with trial spectral bounds | 0.501 | 0.302 |
| Harmonic matrices with idealized spectral bounds | 4.338 | 2.765 |

For scale the initial linearized maximum is 76.799 and a proof would need a strict negative maximum on a continuum. The last two rows use **uncertified** parameters. In particular the idealized case bounds the largest eigenvalue by the mean over the harmonic space, impossible in some degrees even by rank.

## Inputs and procedure

Use the [kissing search](../../search/README.md) with its dependencies and attribution, including Kravatskiy's routines and initial data. Start an experimental continuation from the 6999 fit. The relevant shell commands in the search environment were

~~~sh
export RANK=1 OMP_NUM_THREADS=7 OPENBLAS_NUM_THREADS=4
mkdir -p cur
python solve.py f6999.npz -s 6910 -p cur/k -t .47 -r 156 -l 565 -k 13 -u .91 -n 40 -m -14
~~~

[Saved case](case.npz) is the fit and sample lists from iteration 36. [Sample weights](mass.npz) are from iterations 29 through 37. In each, take the componentwise product of the multipliers and the objective rescaling, normalize to total mass one, drop weights at most $10^{-11}$ and give this iteration weight $1/9$. Symmetrize in the three inner products. These weights are indicative only. They are **not** feasible for all of the earlier constraints.

The [trial](trial.py) takes one quadratic-penalized first-order step with the existing search and again with nonnegative linear prices for the new inequalities below. The sampled maximum is over 2197 triples. The printed maximum by active constraints in the second row has a residual about 0.002 on the complete list. Different linear algebra libraries can change this experiment.

## Dispersion and mean direction

Write $t,u,v$ for the three inner products of distinct unit vectors, $t,u$ incident to a root. For a center $c$ use weights $w(t)=(1-r|t-c|)_+$. For each root apply [the dispersion theorem](../spread.pdf) to the weighted points dilated to radius two. In the case $T=6.36$ the following quantity has nonnegative mean over triples, where $n=6910$ is the number of directions.

$$
 w(t)w(u)e_T(8-8v)-\frac{0.62}{n-2}\left(w(t)-\frac{59}{n-1}\right).
$$

For mean direction, project onto the orthogonal complement of the root and take the squared norm of the weighted sum. Using $w^2\le w$ on the diagonal gives nonnegative mean for
$$
 w(t)w(u)(v-tu)+w(t)(1-t^2)/(n-2).
$$

In the tentative distribution, the cluster at $c=-0.625$, $r=96$ gives a mean weighted population of about 89 and a cost of 0.10 against a required 18.74. The group around $-0.405$ fails the elementary mean-direction check.

The [spacing scan](pulses.py) looks for other clusters with an abnormally small error from a progression. For step $4/k$ in squared distance and variable offset, the squared error in step units is bounded below by the squared sine of $\pi$ times the offset-adjusted $2k(1-v)$, divided by $\pi^2$. The smallest mean of this lower bound over offsets is computed by one complex sum. Compare with Theorem 2 at $q$ the nearest admissible integer when $\delta\le1/2$. Taking zero nonzero small eigenvalues in the minimum shows that the bound returned by the theorem in step units cannot exceed a quarter times population. Thus a ratio above one in the scan rules out a violation of the weighted bound **on that sample** by this test at the sampled steps. None of the four largest groups looked promising for this argument on the mesh $k=1,1.005,\ldots,12$.

## Harmonic matrices

Let $Y_i$ evaluate the degree $i$ real harmonics, normalized so $G_i=Y_iY_i^\top$ has entries $P_i(t)$ for normalized Gegenbauer polynomials in dimension sixteen. Put $h_i=\dim\mathcal H_i$, $\ell_i=n/h_i$, $\delta=[i=j]$, and suppose $\lambda_{\max}(G_i)\le L_i$. Then
$$
 Q=Y_i^\top Y_j-\delta\ell_i I,\qquad
 M=Y_iQY_j^\top=G_iG_j-\delta\ell_i G_i,
$$
where for different dimensions we omit the identity term entirely. The inequalities used are
$$
 \sum_{a\ne b}\big(2F(t_{ab})M_{ab}-F(t_{ab})^2\big)
 \le\|M\|_F^2\le L_iL_j(\mathrm{tr}(G_iG_j)-\delta n\ell_i)
$$
and
$$
 \mathrm{tr}(G_i^3)\le n\ell_i^2+(2\ell_i+L_i)
    (\mathrm{tr}(G_i^2)-n\ell_i).
$$
The first follows by completing squares, then using operator norms on the two sides of $Q$. For the second sum $(\lambda-\ell_i)^2(L_i-\lambda)\ge0$ over the $h_i$ eigenvalues of $Y_i^\top Y_i$. All terms expand into pairs and triples. Fit $F$ by linear interpolation of trial conditional averages. The [variance scan](variance.py) estimates $L_i-\ell_i$ using the square root of the total squared deviation of the eigenvalues, with the sum of squares estimated by an ordinary spherical linear program on a grid.
