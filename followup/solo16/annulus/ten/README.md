# One complete contact set

[Six-page proof](ten.pdf) · [Source](ten.tex) · [Companion classification](../../modular.pdf)

For unit balls assume that all squared distances below 12 belong to 4, 6, 8, 10. A center with 4320 contacts then forces integer products of every one of its contact steps with every step to another center within squared distance 10. We apply this to show that if every center has 4320 contacts, the packing is periodic of Barnes–Wall density, with all squared distances even. The argument allows nonlinear patterns. It is a research draft for review.

The proof is by hand. The optional command `python check.py` recomputes the mixed moments by Gaussian pairings and checks the last 15 exclusions by enumerating multisets of integer products. The check uses exact rational operations in the Python standard library. The printed proof uses inequalities and one congruence instead of enumeration.

We have not proved an upper density bound of Barnes–Wall for all packings satisfying just the four-distance condition in this note. With the extra exclusion of the interval (12,14), the [five-distance argument](../short/short.pdf) gives that upper bound and also permits a positive, unspecified tolerance.
