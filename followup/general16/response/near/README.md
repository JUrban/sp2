# Ordinary counts of near contacts under the weighted mean test

[Parent theorem and proof](../response.pdf) · [Verification](check.py) · [First log](check.log) · [Second log](audit.log)

Let $r$ be the density relative to Barnes–Wall, $H$ the mean weighted
neighbor count, $T$ the mean weighted ordered triangle count and
$E_M=T-MH$, as in Section 1 of the paper. Write $N_b$ for the **unweighted**
mean number of other centers at squared distance **strictly below** $b$.
For any joint limit of these quantities with $r\ge1$ and $E_M\le0$,

$$
 N_b > A + B(r-1) - C E_M
$$

for each row below. No distance restrictions are needed.

| $M$ | $b$ | $A$ | $B$ | $C$ |
|---:|---:|---:|---:|---:|
| 280 | 4.05 | 739 | 281899 | 0.1549 |
| 280 | 4.10 | 2576 | 137784 | 0.0745 |
| 280 | 4.20 | 3541 | 65840 | 0.0342 |
| 276 | 4.01 | 1217 | 1694802 | 0.9758 |
| 276 | 4.02 | 2740 | 837526 | 0.4804 |
| 276 | 4.10 | 3961 | 156202 | 0.0873 |

Thus even when the average weighted common-neighbor count is allowed
to be 280, a 1% improvement on Barnes–Wall would require an average
of more than 3557 neighbors below squared distance 4.05. If instead
$E_{276}\le0$ and $r\ge1$, the parent theorem gives $H>4280.61$ and
$E_{280}<-4\cdot4280.61$. The first row then forces more than 3391
neighbors below 4.05. These counts do not imply exact contacts.

## Proof

Use the certificate conditions of Section 2 of the parent paper with
the following change to (2.3). Replace $s p_x$ by
$-\mathbf 1_{x<\tau}/L$, with $\tau=(b-4)/2$. The fields `cut` and `den`
are the rational numbers $\tau,L$. The argument of Proposition 5 now
gives

$$
 N_b \ge L \big(5000rD J(0)-5000P(0)-h-\eta E_M\big).
$$

The omitted square has the favorable sign. The pair summation and
all triple tests are unchanged. The discontinuity of the new term causes
no limit issue because the proof sums it before taking a joint limit.

Run `bash replay.sh 6` in this directory. The two implementations
check the diagonal on $[0,\tau]$ with credit $1/L$ and on $[\tau,1]$
with zero credit. Thus the credit need not be given at the right
endpoint. In the first method the two signs are checked with polynomial
arithmetic and in the second by interpolation at the same degrees as
in the parent proof after affine substitution on each interval.
The printed integers use floors after inserting the rational lower
bound on $\pi$ from the parent proof. The actual intercept is strictly
larger. The last column rounds $L\eta$ down, valid under the indicated
sign restriction on $E_M$.

The fit can be reconstructed separately with `bash refit.sh` using
six workers and the numerical packages listed in the parent guide.
Several other sampled fits failed exact sign tests on long chords.
Only the six certificates passing both checks are included.
