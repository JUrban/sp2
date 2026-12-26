# Three simultaneous bounds with smaller constants

Let $\Delta_n$ be the supremal fraction of space occupied by congruent balls in $\mathbb R^n$. Put $\gamma=\frac12\log(2\pi/e)$ and
$$
 B_t(n)=\frac{\log\Delta_n+\gamma n+t\log n}{n^{1/3}} .
$$
**Theorem.** For every integer $n\ge1$,
$$
 B_0(n)<2.837,\qquad
 B_{1/8}(n)<2.8596,\qquad
 B_{1/3}(n)<2.8991 .
$$
There is a finer result for $65\,537\le n<10^8$. In [the table](coefficients.csv) find the row whose closed interval contains $n$. Its last column $C$ gives
$$
 \log\Delta_n<-\gamma n+C n^{1/3}.
$$
The 2,356 disjoint intervals cover 99,934,463 additional dimensions beyond [the individual bounds](../../results.csv). Their endpoints need no interpolation.

## Proof

Use the [averaged graph estimate](../../a57/strong/proof.md) with its notation and [Arb implementation](../../a57/strong/enclose.py). The starting point is the orthogonal group construction in Chapter 2 of [Ten Advances](https://cdn.openai.com/pdf/ten-proofs-oai.pdf#page=50) with the [first-row and angular estimates](../../a57/README.md). Briefly, a nonnegative vector on a graph of interlacing weights gives the upper bound
$$
 1+\log((n+2)/3.76)+\log P+\tfrac n2\log((1-q)/2)
$$
on $\log\Delta_n$, where $q$ is its Rayleigh quotient and $P$ the dimension cost of the vector. One averages the bounds over shifts and random rounding, refines the cost by retaining its curvature, and controls the quotient using overlap moments. The last row is especially short. Its exact discrete distribution, including zero, is important near a change in the number of ambient rows. The continuous approximation is only used on the earlier rows.

For each interval $[l,r]$ the index in column three selects one of the ten [previous interlaced lists](../../a57/strong/ranges.py) or three [additional choices](trials.py), counting from zero. Use $p$ ambient rows, $m=n-2p-1$ and the interlaced list $a_1,b_1,\ldots,b_{p-1},a_p$. Set
$$
 \alpha=a_p((l+r)/2-2p-1)
$$
and let the final ratio vary as $\alpha/m$. Use the discrete vector proportional to $(c^j/j!)^{\nu/2}$ through the indicated $J$. Its center $c$ is proposed from $\alpha$ plus the listed offset. The intermediate profiles are degree-seven powers of $1-z^2$ with widths proportional to $\sqrt{ma_i}$. Use the longitudinal perturbation on **every** interval. The longitudinal scale is $L_0m^{1/3}$ with $L_0=8.32$ on indices 0 to 4, $8.29$ on indices 5 to 9, and the indicated value otherwise. The quadrature order is 48, with the error bound from the graph estimate.

[intervals.py](intervals.py) applies the last displayed inequality of the graph proof to the whole interval. In particular its leading term uses a derivative enclosure while $a_p$ varies. Binary floating point only proposes parameters such as $J,c$. It suffices that the chosen values, read as integers and decimal strings, pass all support, interlacing and integral tests. Each computed enclosure for the bound on $B_0$ lies strictly below the printed $C$. Since $(\log n)/n^{1/3}$ decreases here, $C+t(\log l)/l^{1/3}$ suffices for $B_t$. The comparisons use Arb, with all maxima in the log rounded for display only.

For $1\le n\le65\,536$ use the [small-dimensional estimates](../../a57/strong/README.md#through-dimension-65536) and the [verified integer-vector table](../../a35/README.md) directly. For $10^8\le n\le2\cdot10^{12}$ use the [scaled graph inequality](../../a57/uniform.md). On each remaining interval it gives
$$
 \log\Delta_n+\gamma n\le\epsilon n+c n^{1/3}+b .
$$
For each proposed constant $K$, writing $y=n^{1/3}$, compare $\epsilon y^3+(c-K)y+b+3t\log y$ with zero at both endpoints. Convexity holds because $6\epsilon n\ge1\ge3t$ throughout, verified at the lower endpoint. The script checks these endpoint inequalities along with every small dimension. For larger $n$ apply the [infinite-tail argument](../../a57/strong/README.md#from-100-million-onward), or use the stronger [secant theorem](../secant/README.md) directly. In the latter case $B_t(n)<t(\log n)/n^{1/3}<1$. This proves all three assertions. $\square$

## Replay and search

Run from the root with assertions enabled and python-flint installed.

~~~sh
python -B sprint/lead/continuation/intervals.py
~~~

The [replay](replay.log) includes the two ends of the range. For the individual integer vectors and the other analytic inputs also run the blocks, uniform and exponent checks in [the replay guide](../../REPRODUCE.md).

Optional regeneration uses four independent jobs. In the directory containing this note run the commands below. The verifier checks the final decimal coefficient against the directed upper bound independently of how it was rounded.

~~~sh
for i in 0 1 2 3
do
    python -B generate.py "$i" "/tmp/range$i.csv"
done
cat /tmp/range[0-3].csv | cmp - <(tail -n +2 coefficients.csv)
~~~

The optional [search](tune_trials.py) changes logarithmic row ratios along the eigenvectors of a numerical Hessian with step sizes inversely proportional to square roots of curvature magnitudes. This reduces the disparity between sensitivities to shifts of the first and last rows. Widths, the center of the discrete distribution, its power and the longitudinal scale are fitted jointly. Search examples are the arguments `3100000,7,6 3110000,6,40 292000,2,5` corresponding to the three additional profiles. Solver output is dispensable.
