# How many neighbors can fit just outside contact?

[Proof](proof.md) · [Kissing bound](../../record/README.md) · [Full annulus](../full/README.md)

Consider arbitrary unit ball packings in dimension sixteen. At any center count all the neighbors through the indicated squared distance, inclusive. The bounds also apply to spherical codes in dimension sixteen with the indicated maximum inner product.

| Squared radius | Maximum product | Upper count | First cover | Second cover |
|---:|---:|---:|---:|---:|
| 4 | 1/2 | [6999](../../record/kiss.pdf) | [log](../../record/6999/cover.log) | [log](../../record/6999/full.log) |
| 4.002 | 1001/2001 | [7031](2/witness.json.xz) | [log](2/cover.log) | [log](2/full.log) |
| 4.01 | 201/401 | [7161](10/witness.json.xz) | [log](10/cover.log) | [log](10/full.log) |
| 4.04 | 51/101 | [7670](40/witness.json.xz) | [log](40/cover.log) | [log](40/full.log) |

Run any one of these commands using Python 3.10+ and a C++20 compiler with OpenMP. It runs both checks and compares all checker inputs. The first argument is the excess over four in thousandths. The second is the CPU limit. Omitting the last argument gives a self-contained verification with no third-party numerical library. The second implementation uses the included [Kravatskiy source](../../record/kr/) and the [extensions for 6999](../../record/).

~~~sh
bash verify.sh 2 8 both
bash verify.sh 10 8 both
bash verify.sh 40 8 both
~~~

## Comparison with the contact weight

When **all** the neighbors counted are at squared radius exactly $4.01$, the total of $G_c$ over them is below 7016.48 at $c=24576/5$, below 6999.83 at $c=5300$, below 6998.96 at $c=5320$, and below 6991.17 at $c=5500$. The bound on cardinality alone gives none of these numbers for neighbors at mixed radii, since moving inwards can increase their weight.

For a constant shell of squared radius $4.04$, the corresponding bounds are $7067.32$, $6999.90$, $6996.40$ and $6964.86$ by the second run.

For a constant shell of squared radius $4.002$, the corresponding bounds are $7002.41$, $6999.09$, $6998.91$ and $6997.36$. The same coefficient of $5320$ gives a total below $6999$ on each of the three constant shells.

To verify these comparisons, [score.py](score.py) uses the increasing seeds from [shared.pdf](../../../defect/interpolate/full/even/quad/reverse/pay/shared.pdf) and the upper tail bound on $D$ in [soft.pdf](../full/soft.pdf), Section 4. Integrate the exponential on each interval of width $1/8192$ between $1/16$ and $2$. Use the right endpoint for $j$, the left for $k$. Before $1/16$ use $j(1/16)$ and zero, respectively, and from two on use $j(t)\le 2e^{4\pi t}(1+50e^{-2\pi t})$ and $k(t)\ge0$. This gives an upper bound since the sine is positive on the first annulus and $c\ge C$. The second evaluation uses another theta formula and width $1/10240$. Both require python-flint.

~~~sh
python3 -B score.py 2 7031 | diff -u 2/score.log -
python3 -B score.py 2 7031 theta | diff -u 2/score2.log -
python3 -B score.py 10 7161 | diff -u 10/score.log -
python3 -B score.py 10 7161 theta | diff -u 10/score2.log -
python3 -B score.py 40 7670 | diff -u 40/score.log -
python3 -B score.py 40 7670 theta | diff -u 40/score2.log -
~~~
