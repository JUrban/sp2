# What the center values can certify

[Nine-page proof draft](frame.pdf) · [LaTeX](frame.tex) · [Initial question](plan.md) · [The saturated construction](layers/plan.md) · [Sampling estimate](../README.md)

Given arbitrary values on any two-separated set, take the least energy of a function interpolating them with the [exact modular weight](../../prob.pdf). This includes the best lower bound obtained from prescribing the signed field on those sites and using only the Hilbert space norm. Theorem 1 bounds the minimum above and below uniformly on finite sets and period tori. For data of one sign, in particular the center deficits, the improvement over the first scalar bound can be at most a factor **9/8** for the first weight or **25/24** for the second.

Theorem 2 gives periodic examples arbitrarily close to Barnes–Wall density **from below** in which the signed pair sum, even minimized over marks, exceeds the interpolation cost on the centers by an arbitrarily large factor. For the unmarked bound the examples can be **saturated**. The typical mechanism in the latter examples is a stack of fifteen-dimensional layers. Increasing the squared height by $t$ starting at three produces signed cost of order $t$ while the center deficits cost only $O(t^4)$ after squaring. A finite covering calculation keeps the packing saturated, and a mixture with Barnes–Wall and a filled interface brings the density close to the target.

The saturated examples do allow collective improvements. The result gives no obstruction to using contact rigidity, more data than the values at the centers, or a stronger density hypothesis. In particular it leaves the general theorem open.

## Replays

Run from this directory on Linux with Python 3.10+ and python-flint. Keep assertions enabled.

```sh
python -B lower.py --jobs 12
python -B lower.py --jobs 12 --strict
python -IS layers/cover.py
python -B layers/pressure.py
python -B layers/pressure.py --strict
```

* The [two](lower.log) [runs](strict.log) use the same [rational input](data.txt) and change precision, expansion lengths, cutoff and both grids. The script reuses the [Laguerre routine and polynomial tests](../verify.py) and [distribution functions](../../check.py) of the parent checks. Those are needed to reproduce the **upper** majorants and the identities for the weight as well. See their separate replay instructions.
* The [joint covering check](layers/cover.py) needs only integer and rational arithmetic in the standard library. The [log](layers/cover.log) gives the counts of the thirteen outcomes on 32,768 labels.
* Both [first](layers/pressure.log) and [second](layers/strict.log) checks of the variation prove the unnormalized derivative exceeds $0.0001$. They enclose values on full intervals before integration. The analytic tail estimates are in Section 8. No assumption is made about the variant with marks for this saturated example.
