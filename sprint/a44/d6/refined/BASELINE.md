# The existing D6 witnesses at full precision

The exact count comparison in [counts6.py](counts6.py) improves the [previous result](../LIFT.md) with no changes to any angular, radial or clique witness. It gives a finite average crop gain of $0.00361382284$. The density is strictly below $0.400228501740670$ from the crop alone, or **$0.400196483460530$** with [the exterior theorem](../../../a19/README.md).

Run the following from the project root using NumPy and python-flint, with assertions on.

~~~sh
venv/bin/python -B sprint/a44/d6/refined/counts6.py
venv/bin/python -B -c 'from sprint.a19.certify import verify; verify(6)'
~~~

The [replay](baseline.log) includes the D6 local checks with Li's (P) and (T) as external inputs. To check those signs independently run the [full audit](../README.md) with `--full`. The exterior calculation is needed only for the second bound.

## Counting

Use the [original charges](../LIFT.md), in millionths. Write $n,m$ for the near and middle counts. For a selected set of $k$ near directions the uniform payment is $0.009\binom k2$. For $k=77,78,79$ add the full clique constant from [lift.py](../lift.py), using the retained radial slope and the residual $0.0232$ on three-cliques. For $k\le78$ use the angular inequality in [a45](../../../a45/README.md#3-a-three-point-certificate-for-the-remaining-sum). Its derivation applies also at 58 as each pair occurs at most 77 times and $q\ge0$. At 79 use the degree-eleven joint comparison. To compute the diagonal constant of any angular witness, $W(1,1,1)$ is the sum of all entries of the block of degree zero, since all other harmonic terms vanish at coincidences.

For $m\ge6$ average the six marked estimates at price 270 for any six marks. Even a pair of marks is charged at most $2\cdot270/6=90$. This gives the full lower bound $4178.53434$ without any deduction. For $3\le m\le5$ and $n\ge58$ use three marks and deduct 270 as before, then use 58 near directions. At $n\le57$ in this middle-count range use the radial test indexed by 78 with at most five middle deductions.

For $m\le2,n\le74$ use the radial test at 78. For $m=2,n\ge75$ first average prices 90 and 270 for each mark in its actual segment, then average the two marks, deduct 90 and add the angular and uniform gains for 75 near directions.

For $m\le1$ use the radial test at 78 through $n=77$ and include the angular and uniform gains on 75 near directions at $n=75,76$, or the angular, uniform and clique gains on 77 directions at $n=77$. For $n\ge78$ use $\min(n,79)$ directions and all three gains. Use the actual marked row if $m=1$. Otherwise use the radial row at $\min(n,80)$. The checked radial slope signs justify taking endpoints of all the count intervals.

The minimum occurs at $n=79,m=0$, with radial, angular, clique and uniform contributions respectively
$$
365.5632265989\ldots+2562.0897647276\ldots+658.4408526226\ldots+27.729
>3613.82284 .
$$
All decisions use exact rational numbers or Arb enclosures. The sum applies after grouping triangle transfers over a finite set. The density argument is unchanged from [a45](../../../a45/README.md#5-numerical-verification-and-density), using the saturated periodic crop fraction $12499/12500$ for the exterior result.
