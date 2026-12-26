# The degree-eleven certificate and integer clique counts

For any finite set of centers at minimum distance two in six dimensions, the average volume of the union of radius-$\sqrt{1.67}$ balls, per center, is at least
$$
 1.67^3 \pi^3/6 - t/2 + 0.003600>12.911892144812513,
$$
where $t$ is as in the [main proof](README.md). Hence the packing density is strictly below **0.400228930205722**. Combined with [a19's exterior estimate](../a19/README.md) it is strictly below **0.400196911891305**. Use the same [verifier](verify.py) and [Li inputs](README.md) as before. This note gives the changes to the [degree-ten argument](JOINT.md), in the same units of millionths.

## Joint angular test

Replace the degree-ten data in section 1 of that argument by the [degree-eleven data](joint11.json). Use Chebyshev lists through degree $11-l$. The [joint verifier](fused.py) now uses $-0.50,-0.15$ in place of the extra cut at $-0.40$, keeping the actual charge 45 for $0.30\le u<0.49$. The endpoint $0.49$ belongs to the interval on its right, where the formula $4000(0.5-u)$ is tested. The error tolerance is $0.00023$. For any 79 near directions the result is
$$
 \sum_{i<j}q(u_{ij})+\sum_{i<j<k}\sigma_{ijk}>2557 .
$$
For 77 or 78 near directions the original bound (3) in the main proof still gives 1933 or 2038 with $\sigma$ replacing $\tau$, since the original test uses only the contributions in $\sigma$. In all three cases every three-clique retains $0.023$ of slack by [a44's perturbation argument](../a44/d6/SHARP.md).

## Changed clique polynomials

Fix a subset of $N=77,78$ or $79$ near directions. The graph on these vertices still has the edge threshold $0.48$. Use the construction and recurrences of [the clique proof](CLIQUES.md) with $N$ in place of 79. Here are the changes, checked in [threshold.py](threshold.py).

Replace the three rows of coefficients by the rows of **coefs** in that file. Move the lower nonedge threshold from $0.20$ to $0.15$. The first thresholds in the projection table become $0.15,-2/15,-0.275$. The one-anchor argument still uses $0.48^2>2/15$ and the two-anchor bound on the magnitude of the negative derivative uses $(0.38+0.275\cdot0.38/0.8)/0.647<1$. The upper endpoints and derivative bounds are unchanged.

As suggested by a44, use the integer common-neighbor count $m$ to obtain $m^2\ge45m-506$ and $m^2\ge21m-110$, by taking products of consecutive integers. Thus $b_1=45c_1-h_1,\ b_2=21c_2-h_2$, with $506,110$ replacing $z_1^2,z_2^2$. The new $B=b_1b_2-110c_2$ and both $b_i$ are positive. Put
$$
 K=B N(Nc_0-h_0)-506 b_2N c_1,\qquad
 L=b_1 N(Nc_0-h_0)-506 N c_1 .
$$
Combine the ordered counts as $aK_4+bK_3$ for $a=0.1672/24,\ b=0.023/6$. The constant $aK+bL$ now exceeds $455,552,651$ for $N=77,78,79$ respectively. As before the coefficients of $H_0,H_1,H_2$ are
$$
 d_0=2(aB+bb_1),\qquad d_1=28(ab_2+b),\qquad d_2=364a.
$$
Including the geometric errors, the cost coefficients against $\mathcal E$ and $G$ are bounded by $7(10d_0+10d_1+13d_2)+36v\cdot850<6000$ and $756(ab_2+b)+25d_2+36v\cdot91<700$, respectively.

## Changed near-pair charges

Replace $W_*$ by
$$
 W_{**}(u)=\begin{cases}
 0&u<0.15,\\
 \sum_{j=0}^2d_j(y_j(u)-y_j(0.15))&0.15\le u<0.48,\\
 700(0.5-u)_+&0.48\le u\le0.51 .
 \end{cases}
$$
This bounds the nonedge costs since each $y_j$ is increasing on $[0.15,0.48]$ and $y_j(0.15)\le0$. For every near pair, the [same pair algorithm](PAIRS.md) directly verifies payment of
$$
 q(u)+W_{**}(u)+0.009 .
$$
On nonedges above $0.15$ this includes a degree-nine polynomial in the cosine, added before the degree-24 Bernstein transform. The nonedge term is below 10, by monotonicity and the endpoint check. Thus when the opposite side is middle the previous payment of 240 still suffices for two copies of 90 together with $45+14+0.009$. All other transfers are unchanged. This replaces the previous charge everywhere.

The combined estimate for the chosen subset now reads
$$
 10^6J_x + 0.023 K_3/6 + \sum W_{**}(u_{ij})+6000\mathcal E
 \ge aK+bL .
$$
Here the sum ranges over pairs in the subset and $\mathcal E$ is the sum of radial excesses there. Outside neighbors do not harm this inequality. The pointwise excess of the cubic Bonferroni bound is nondecreasing with multiplicity, so the four-cap credit may be used for any subset.

## Cases

For a middle mark the [tangent verifier](tangent.py) also checks an additional $0.006(d_i-2)$ on the right of each unscaled test at another near neighbor. This covers $6000\mathcal E$ when the mark is used. Without a mark the radial comparisons already provide $20000\mathcal E$.

Use the same case analysis as in section 3 of the [degree-ten proof](JOINT.md). For three or more middle neighbors, or at most 74 near neighbors, the old bounds exceed 3600. For two middle and at least 75 near neighbors, mixing and averaging the marked comparisons still gives $(1399+4178)/2-90+1727>3600$. With at most one middle and 75 or 76 near neighbors the bound exceeds $1475+2\cdot1325-1200+1727$.

For 77 or 78 near neighbors and at most one middle neighbor, use its marked estimate if present, otherwise the radial comparison for $k=78$. Either gives at least 1399 in addition to the radial excess charge. The total therefore exceeds $1399+1933+455$ or $1399+2038+552$ respectively. With 79 or more near neighbors choose any 79 for the angular and clique estimates. The marked or radial constant is at least 365, using $k=79$ for exactly 79 with no middle neighbor and $k=80$ above that. We obtain more than
$$
 365+2557+651+0.009\binom{79}2>3600.
$$
Summing and applying the density argument proves the result.
