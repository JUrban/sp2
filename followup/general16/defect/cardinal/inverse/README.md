# Interpolating on an arbitrary packing

**[Global estimates](global/README.md)** improve the normalized spectral bound to one half at the endpoint $128/45$. A [sharp family of interactions](global/price/README.md) holds on arbitrary nonnegative measures in dimension sixteen. It includes a finite additional term that still obstructs an ordinary sphere packing bound.

[Seven-page draft](inverse.pdf) · [TeX](inverse.tex) · [Plan](plan.md) · [Input kernel](../cardinal.pdf)

A uniform estimate in dimension sixteen without a periodicity, arithmetic or structural assumption. For any packing $P$ of minimum separation two, the signed cardinal function $C$ satisfies
$$
     \sum_{y\in P,\ y\ne x}|C(y-x)|<0.482 \qquad(x\in P).
$$
Although its Fourier transform changes sign infinitely often, the matrix $D_P=(C(x-y))_{x,y\in P}$ has spectrum in $[0.518,1.482]$. Its inverse has nonnegative entries and exponential decay. This gives a canonical choice of positive weights $1\le w_P<1.931$ for which the signed field $\sum_{x\in P}w_P(x)C(\cdot-x)$ is exactly one at all packing centers. A one-site vacancy in Barnes–Wall gives an example where the field exceeds one elsewhere.

**Open test.** Is the spatial mean at most one? This would give sharp packing density with the extra correction in (2.1). Section 3 compares this question to the stronger sampling problem from the [independent movements paper](../phase/README.md). The [earlier estimates from positive multipliers](../prob/sites/README.md) concern different matrices. The row estimate by itself gives no new numerical density bound.

## How to check

In this directory with Python and python-flint (tested with 0.9.0), assertions enabled, run

~~~sh
python3 -B angles.py
python3 -B audit.py
python3 -B audit.py --strict
~~~

* [Angular checker and rational inputs](angles.py). The first check uses only the standard library. Sixteen rational two-by-two blocks, 21 squared-radius bins and univariate Bernstein tests on 231 intervals bound the first annulus. Two short lists of roots suffice for the next one.
* [Combined checker](audit.py) · [log](audit.log) · [finer run](strict.log). Section 5 writes the kernel on the tail as a sinc factor times a Laplace transform of an explicit probability distribution. Move the masses left and round out. The finer run repeats the same argument with 320 bits instead of 256, 14 terms instead of 12, 450 steps per unit through six instead of 300 through five, 126 binary places in the fixed point arithmetic, and narrower intervals in squared radius above six. All four contributions meet the bounds on page four on both runs.
* To rediscover the first certificate, optimize positive blocks for each of degrees 0 through 15. Minimize an upper bound on the 21 products of diagonal and sampled radial maximum, starting with constraints at upper cosines and a sparse angular grid. Repeatedly add the worst extrema found from the derivatives in a Chebyshev basis. The exploratory run used Clarabel via CVXPY with blocks scaled by 5000 and a small trace penalty. Round at nine places, add two units in the last place to each diagonal and increase the scale to 5020. Only the final explicit inputs are needed in the proof.

These checks handle the finite estimates. The argument, including the normalization of the earlier kernel, still needs independent mathematical review.

## Beyond the inverse

* [The modular comparison](law/README.md) compares $|C|$ to the absolute value of the normalized modular function by stochastic order and proves the mean test in the original bands.
* [The endpoint energy](elastic/README.md) replaces the interaction coefficient one by $128/45$, the largest value allowed by dilation. It holds on small deformations of Barnes–Wall without any separation assumption. [The contact-triangle identity](elastic/star/README.md) gives a short, computation-free way to control vector motions by length changes. [Every periodic even optimum](elastic/full/README.md) passes the endpoint test on the same kind of small deformations, including nonperiodic placements.

All statements here are research results awaiting independent review. Global validity of the endpoint inequality on all packings, or even the coefficient-one mean test on all packings, remains open.
