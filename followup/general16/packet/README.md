# Numerical test of long-range phase coherence

**Decision.** Leave this route on hold. The [oscillation](plan.md) in one radial fit is strong, and the most direct attempt to interpret it using actual contact pairs runs into angular constraints. The radial reoptimization can evade a large change in this one statistic at very little cost. All results on this page are exploratory, including the constraints on the fit. There is no new certified bound here.

Take two different sites $x,y$ with $M$ contacts each. Average $1-\cos(8\pi bt)$ over the $M^2$ pairs of contact directions with mutual product $t$. An angular test uses an even polynomial $H$ majorizing the cosine on $[-1,1]$ and a polynomial $K$ with normalized Gegenbauer coefficients $k_j\ge |h_j|$ at every degree. If $K\le\alpha$ on $[-1,1/2]$, the loss is at least
$$
1-(K(1)+(M-1)\alpha)/M .
$$
Indeed in each harmonic degree the cross term is bounded using half the sum of the two squared norms. The sampled linear program at $M=7300$ and $b=0.742$ suggests a lower bound of $0.23939$. Actual packings can have variable degrees, and the majorant and sign constraints in this experiment are sampled.

Now suppose the four squared cross distances between two oriented contact segments have the same intensity marginals as the fitted spatial multipliers, including the zero atom. This would be natural for a regular contact graph. Merge nearby atoms within $0.35$ and cut at squared distance $87$. Impose the Gram condition for two segments and invariance under reversal and exchange. Given the first cross distance and the length obtained by moving only the other endpoint, the direction of the step from the first site against the initial segment has bounded harmonic moments. We estimate the bounds by optimizing the harmonic norms for a star on a cosine grid and applying Cauchy–Schwarz. Impose these tests at the first two degrees for first cross distances squared in $(0,44)$. At initial squared distances near $17.55,20.24$ the resulting maximal losses are about $0.197,0.175$. See [the rows](test/ro2-7300). The conflict with $0.23939$ is diagnostic only. Marginals near the cutoff and low-mass atoms are particularly unreliable.

Finally estimate the value of even a very strong additional radial restriction. The simplified test reserves one high Laguerre coefficient to include a freely signed multiple of
$$
e^{-\pi a s}\,(c+\cos(\pi(bs+0.02)))\,\min(1,\max(0,(90-s)/20))
$$
on the spatial side, $s$ the squared distance. This models forcing the corresponding off-diagonal statistic to vanish. No such restriction has been proved, and some such choices would exclude actual packings. At $c=0$ the [fitted objective](test/cel) improves by about $0.000095\%$ at $a=0.10$, and $0.00123\%$ at $a=0.15$. The effect can be appreciable on the weaker bare two-point fit. The small change on the stronger fit makes this specific approach a low priority. A joint constraint using several frequencies could have a different effect.

## Reproduction

Use the repository Python environment with NumPy and SciPy, and limit BLAS and OpenMP threads to one. Starting in [test](test), run in a temporary directory to keep the generated multiplier files out of the repository.

~~~sh
T=$PWD
cd "$(mktemp -d)"
python "$T/theta.py" 103 0
python "$T/theta.py" 103 1
PYTHONPATH="$T" python -c 'from osc2 import env; print(1-env(.742,24,28,7300,mode=1).fun/7300)'
python "$T/rowloss.py" 2 7300
python "$T/ceiling.py"
~~~

The last command runs seven processes. The log order can change. File suffix 0 uses the fixed local parameters of [flat](../flat/README.md) and 1 uses only the two-point restrictions. The sampled optimum and its multipliers depend on solver tolerances. The input [fit](../flat/fit.npz) is in Git.
