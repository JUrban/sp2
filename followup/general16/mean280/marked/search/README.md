# Replaying the numerical fits

Run `bash replay.sh` here. A fresh temporary directory holds the logs,
the compiled search library, solver states and candidate coefficient files.
The script prints the directory name. It stops on solver errors and reports
whether each candidate is byte-identical to the committed file. One replay
under Python 3.12.3, NumPy 2.5.5, SciPy 1.18.1 and GCC 13.3.0 produced
all three matches. Compiler and linear algebra differences can change the
rounding, in particular the choice of eigenvectors in the export.

This is a numerical refinement from the three included checkpoints.
The NPZ files contain the model parameters, coefficient vector and
factors, sample pairs and triples, multipliers and objective. These are
starting values, with no validity requirement. In particular a candidate
for the exact-contact case that looked good on the search grid failed
on a triple with zero Gram determinant. Testing such triples directly
in the numerical search helped resolve this.

* [Fit](fit.py) parameterizes positive semidefinite blocks by factors,
  linearizes the violations and applies a regularized minimax step with
  backtracking. Each step retains some of the rows with largest
  violations and largest multipliers.
* [Linearized solve](fast.py) uses a predictor-corrector method on
  selected rows and updates the working set.
* [Separation](bound_fast.cpp) searches for violations, including
  on the boundary of the Gram region. This is floating point code with
  aggressive optimizations and can miss violations.
* [Export](export.py) takes fresh factors from eigenvectors, restores
  the scales and rounds to units of $10^{-14}$.

The [proof](../README.md) uses only the committed JSON files and exact
checks. A fresh export needs both checks even if the change in the
objective looks negligible.
