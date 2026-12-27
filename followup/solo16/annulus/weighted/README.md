# Weighted exceptions in dimension sixteen

Read the [eight-page draft](weighted.pdf) and [TeX source](weighted.tex). This extends the [mean count result](../average/README.md). The sharp density claim is conditional. The unrestricted problem is open.

## A simple consequence

For a packing of unit balls suppose that the squared distances between distinct centers **below 11.942** belong to $\{4,6,8,10\}$. Then the proposed bound is the Barnes–Wall density $\pi^8/(16\cdot8!)$. The proof places no restriction at or above 11.942.

## The stronger statement

Suppose only that squared distances below 10 are 4, 6 or 8. At any center take the $n$ neighbors touching it, and let $U$ count those without an opposite. To a pair of contacts with squared distance $s$ assign

$$a=\max(0,\min(1,1.30(s-10),2.65(12-s))).$$

Let $B$ be the sum over ordered pairs. The following local conditions suffice for the same density bound.

| Contacts | Required bound at this center |
|---|---|
| Up to 3900 | None on $B$ |
| 3901 through 4020 | $B\le(125+1.35(4020-n))n$ |
| Above 4020 | $B\le45U$ |

Theorem 1 also permits a sufficiently small positive tolerance, with the size existential. See Corollary 3 for five alternative tests. One allows all pairs at squared distances in $[10,10.02]$ and $[11.98,12]$, together with at most $3U$ ordered pairs in the open interval between them.

## Verification

Run the following in this directory using Python 3.12 with assertions enabled.

~~~sh
python -B replay.py
python -B replay.py --earlier --tables --primary --search
~~~

The first run executes the new standard-library checks. The second runs the earlier checks, compares the digest in the PDF via pdftotext, executes the python-flint 0.9.0 verifiers and repeats the optional numerical searches. Omit the search flag to avoid regenerating numerical inputs. See the [segment README](../segments/README.md) for search dependencies. The optional combined search and one earlier search can report solver accuracy warnings. The proof checks rational data and does not rely on the solver status.

| Calculation | Primary | Other implementation | Generate numerical input |
|---|---|---|---|
| Weights and perpendicular pairs | [weights.py](weights.py) | [weights_cross.py](weights_cross.py) | Coefficients in paper |
| Up to 3900 contacts | [combined.py](combined.py) | [combined_cross.py](combined_cross.py) | [find_combined.py](find_combined.py) |
| Mean counts above 3900 | [energy.py](energy.py) | [energy_cross.py](energy_cross.py) | Earlier comparison tables |
| Contact distance intervals | [windows.py](windows.py) | [windows_cross.py](windows_cross.py) | [find_windows.py](find_windows.py) |

All inputs are supplied. The search scripts write JSON files in the current directory. The replay uses a temporary folder. Both implementations are internal checks. The mathematical arguments and code need independent review.
