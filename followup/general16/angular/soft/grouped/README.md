# A weighted bound for mixed near contacts

[Proof](proof.md) · [Threshold lemma](../weighted.md) · [Kissing bound](../../record/README.md) · [Full first annulus](../full/README.md)

**Result.** In any unit ball packing in dimension sixteen, fix any center. Count its neighbors in the following squared radius groups. The upper endpoint is included. Each group starts just above the preceding endpoint except the first, which starts at four inclusive.

| Group | $z$ | End $4(16384/z)^2$, approximately | Weight |
|---:|---:|---:|---:|
| 0 | 16370 | 4.006845 | 1 |
| 1 | 16357 | 4.013216 | 0.985 |
| 2 | 16345 | 4.019111 | 0.971 |
| 3 | 16335 | 4.024034 | 0.958 |

The weighted sum over the first three groups is strictly below **7220**. Over all four it is strictly below **7244**. In particular with any $c\ge5320$, the sum of $\max(0,G_c)$ through squared radius 4.019 is strictly below 7220 and through 4.024 is strictly below 7244. The step weights alone give at most 7561 neighbors through 4.024. The main gain over separate counts is the constraint on mixtures, for example 6999 contacts leave room for only 255 more neighbors through 4.024.

The proof pushes neighbors out to four levels and checks twenty triples of labels. It does not sum separate estimates on the four spheres. It gives no estimate on the total through six and no improved density bound on its own.

## Replay

From this directory use Python 3.10+ and a C++20 compiler with OpenMP. All angular checks use the Python standard library only. The optional second expansion imports the vendored [Kravatskiy source](../../record/kr/). Use the same layout in an archive. There is no solver step.

~~~sh
bash verify.sh 8 both
~~~

Use the first argument to specify thread count. Replace the second argument with "first" for the first expansion alone. Additional arguments select cases, e.g. use "003 333" for two specific triples. The second expansion checks every polynomial ordinate as well as the price and projection data. Both implementations use the same angular subdivision routine. The checks are internal and the result awaits review.

[Witness](witness.json.xz) · [First cover log](initial.log) · [Integer comparisons](compare.log). Each line prints $N=7220$ for the pair kernel parameter. The actual bound uses the second denominator $M=7244$ when label 3 occurs. The first run used two start depths for local degree reduction. Cases 000, 001, 002, 011, 012 and 013 first tried degree reduction at depth 21. Other cases tried depth 15 first. The replay script starts at 15 throughout.

For the comparison with the modular function use python-flint and the following commands.

~~~sh
python3 -B score.py | diff -u score.log -
python3 -B score.py theta | diff -u score2.log -
~~~

[Effect on the sampled unrestricted problem](diagnostic/README.md). The measured gains are small.

[Clean replay](clean.log) from Git archive 7623a306. The two polynomial expansions gave identical integers for every triple, both modular comparisons matched the logs and all twenty covers passed from depth 15 for the first local tests. The last check visited 57,054,805 boxes including intermediate nodes, with no unresolved boxes.
