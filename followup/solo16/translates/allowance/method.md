# Paying for long vectors in three layers

This note extends [the three-layer angular test](../third.md). It gives the criterion behind the search. Floating point solutions do not certify bounds by themselves.

Keep the layers $0,1,2$ for the lattice $L$ (counted by lines), $C=t+L$ and $E=2t+L$ (counted by vectors). All pairings below are pairings of labelled objects. Squared parameters are $s=|v|^2/4$, with minima $\ell=(1,1,\beta)$ and short thresholds $B_i=1+\ell_i$, where $0<\beta\le1$. Use $N=65535$ and $0<\tau<7/8$. Write $H_i$ for the radial terms and $J_i$ for the full single-object terms including the angular diagonal and the linear term as in the earlier test.

## Two families of parity classes

Give an object of type $i$ the label of $v-it$ modulo $2L$. Use a common class for types 0 and 2, called family 0. Type 1 alone forms family 1. In each class there is at most one short object. Indeed, the two half combinations of objects of the same class belong to the layers in the following table. They are nonzero, and the sum of their squared parameters is half the sum of the two original parameters.

| Same-class objects | Half combinations | Lower bound for original sum |
|---|---|---|
| 0,0 | 0,0 | 4 |
| 1,1 | 0,1 | 4 |
| 0,2 | 1,1 | 4 |
| 2,2 | 0,2 | $2+2\beta$ |

Here take the half combinations of a line $v$ and a vector $w$ in the form $(w\pm v)/2$. For the row 1,1 or 2,2, take a line for the difference and a translated vector for the sum. The zero class of family 0 has no object of parameter below four, by halving. We will use budgets $b_0,b_1$ on $N,N+1$ classes respectively.

For a long object of type $i$ put
\[
  \rho_i(s)=(1-(s-B_i)/\tau)_+^2 .
\]
Call it active if this is positive. For any two objects in the same class that are short or active, both half combinations are **short**. Indeed their parameter sum exceeds the sum of the indicated minima by less than $\tau$, by the upper bounds $B_i+\tau$. When the pair of original objects consists of one short and one active, the half combinations form a wedge of a triangle in the earlier test. The omitted short side and long output are the original objects. When both original objects are active, the halves form a residual pair. In particular two distinct objects of one class give two distinct inputs if these lie in the same layer, since equality up to sign would make an output zero.

## Inequalities

For family $g$ choose $\gamma_g\ge0$. For type $i$ choose $h_i\ge0$ and a nonnegative function $w_i$ on short arguments, vanishing on $s\le B_i-\tau$. Use the following conditions, with $g=i\bmod 2$ and $m$ any nonnegative integer.

* On long arguments $H_i(s)\le h_i\rho_i(s)$.
* $m h_i-\binom m2\gamma_g\le b_g$.
* On short arguments $J_i(s)+m w_i(s)-\binom m2\gamma_g\le b_g$.

In the triangle inequality of the earlier test, for each wedge at which a radial term $H_j(b)$ is used, subtract $w_i(a)\rho_j(b)$, where $a$ is the parameter of the missing short side of type $i$. Use no radial terms for layers above two. For every residual pair of short inputs of types 00, 01, 11 or 02 let $a,b$ be its two output parameters of types $i,j$, respectively. Require the tapered kernel plus $\gamma_g\rho_i(a)\rho_j(b)$ to be nonpositive, where $g=i\bmod 2=j\bmod 2$. All other residual pair terms must be nonpositive as before.

To prove sufficiency first sum the triangle inequalities. Each marked radial term is used at most once by the earlier argument. In a class containing a short object, every active object was marked, by the table. The budget needed in that class is therefore at most
\[
   J_i(s)+w_i(s)\sum_\nu\rho_\nu
            -\gamma_g\sum_{\nu<\mu}\rho_\nu\rho_\mu .
\]
Here the sums use the active objects of the class. In fact every unordered pair of such objects recovers exactly one residual input pair by the table, and that input pair determines these outputs. The recovery is independent of the signs used for lines. All unmarked, inactive radial terms are nonpositive. In a class without a short object the analogous upper bound omits $J_i$ and uses the largest $h_i$ in that family in place of $w_i$. In either case independently retain each active object with probability $\rho_\nu$ and apply the budget test to the resulting count. Taking expectations gives the required bound. The zero class in family 0 needs no budget.

Consequently, in the notation of the earlier Poisson and Gram test with Fourier polynomials $g_j$, the upper bound for **two** translates is
\[
  \frac{512}{8!}\frac{f_0(0)+G_{00}^{(0)}/(2N)+b_0+(N+1)b_1/N}
        {\sum_{j=0}^2 g_j(0)} .
\]
For a packing consisting of three distinct translates in progression one can take $\beta=1$ and multiply by $3/2$.

## Exact checks

In the data, `add` holds $b_0,b_1,\gamma_0,\gamma_1,h_0,h_1,h_2$ followed by the coefficients of the three $w_i$. Use the same common unit as in the earlier proof. The latter coefficients are in the Bernstein basis at $1+(s-B_i)/\tau$ on the final interval of length $\tau$, with a leading zero omitted from each list. The individual prices are bounded by `cap` times the corresponding $\gamma_g$, so only counts up to `cap` need to be tested.

The first checker uses lower bounds on Bernstein coefficients after clearing angular denominators, with directed rounding for triangles. The second uses exact substitutions of positive rays and a different partition. For the new residual tests one checker uses the sum of the two output excesses, their split and the split of the input excesses. The other starts from the two individual output excesses. Their sum must be at least $1-\beta$ for input types 11. Both check the full uncharged test separately.

For the triangles, in variables ranging independently from zero to one above the lower endpoints, an output excess is $1+2x+2y-z$ plus a nonnegative shift, with $z$ the missing short coordinate. Each checker tests on each initial box that at most one price can be active. It keeps both estimates on a box straddling a cutoff. A positive uncorrected lower bound suffices everywhere because the subtracted price is nonnegative. One may discard the radial terms themselves only on boxes where none can be positive.
