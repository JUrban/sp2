# Common neighbors at squared distance 17/8

[Seven-page proof](simplex.pdf) · [LaTeX source](simplex.tex) · [Related result for a right angle](../orbit/README.md)

A pair of centers at this squared distance can have sixteen common contacts at separation one. The contacts would form the facet shared by two regular simplices. In a packing with many such pairs the simplices would have to meet each other. The paper bounds their number even with small errors in all distances.

At a center $O$ count tight neighbors through squared distance 1.0001 and close neighbors through 1.0008. Count unordered close pairs of tight neighbors. Call the **mean** of this count $\Lambda$. Let $\mathcal H$ be the mean number of unordered pairs of close neighbors with mutual squared distance outside the following bands.

| Lower | Upper | Lower | Upper |
|---:|---:|---:|---:|
| 1 | 1.0008 | 2.3992 | 2.4008 |
| 1.0041 | 1.0049 | 2.4992 | 2.5008 |
| 1.56 | 1.6108 | 2.8092 | 2.8408 |
| 1.9992 | 2.0018 | 3.0992 | 3.1208 |
| 2.1242 | 2.1258 | 3.6792 | 4.0008 |

The mean $B$ of the number of full endpoints at a center satisfies
\[
  (240B)^2\ \le\ 2\Lambda(240B+1\,478\,120\mathcal H).
\]
Here a full endpoint at squared distance $d\ge 2.1249875$ has sixteen common tight neighbors, and the sum of the excesses above 1 on all 32 squared distances plus $8(17/8-d)_+$ is at most .0001. The packing may be finite or periodic with any number of centers per cell. In particular with no exceptions one has $120B\le\Lambda$. The proof uses the bands from the [cross-polytope study](../orbit/README.md) first, then in Section 6 gives an extra argument for the wider bands above. No distance restrictions are needed if the cost of exceptions is included.

A linear inequality uses only counts of pairs and triangles. Take a bounded window, for example $2.1249975\le d\le 2.1251$. For each endpoint in this window count common neighbors with weight $(1-v/.00008)_+$ where $v$ is the sum of the two squared distances to the endpoints minus two. Subtract 15 per endpoint. Let $U$ be the mean of this total per center. Then $U\le B$ and for any $u>1/2$
\[
  240(2u-1) U\ \le\ 2u^2\Lambda+1\,478\,120\mathcal H.
\]

## Checks

From this directory run with standard Python 3 and assertions enabled.

~~~sh
python -B scalar.py
python -B second.py
python -B limits.py
~~~

Both the [quadratic bounds](scalar.py) and the [optimization of the extrema](second.py) leave one possible distance pattern in the wider ranges. The [comparisons](limits.py) include the proof that at most five points have this pattern for each choice of two common vertices. The original ranges leave no pattern at all. The checks are internal and the proof is a research draft.

## A use and a limitation

The extra experiment `python -B diagnostic.py` requires NumPy and the three sampled solutions below. The dual weights are converted to proposed triangle and endpoint counts as in the [earlier diagnostic](../orbit/cap/README.md), with one contribution to $\Lambda$ or $\mathcal H$ for every eligible apex. On the chosen window the long edge taper has width .025. See [output](diagnostic.log). The following approximate figures are rounded outwards.

| Samples | $B$ required at least | $B$ allowed at most |
|---|---:|---:|
| [Trace](../trace/README.md) | 637632 | 229481 |
| [Overlap](../overlap/README.md) | 645879 | 270249 |
| [Two-sided trace](../flat/README.md) | 646522 | 271224 |

The concentrated statistics violate the inequality in all three tests. The concentrations are numerical observations. Changing them might cost very little in the objective. This comparison alone gives no new density bound.
