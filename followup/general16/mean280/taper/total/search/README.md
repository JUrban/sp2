# Numerical construction of the three witnesses

[Theorem and two exact checks](../README.md) · [Final search replay](repeat.log) · [License](LICENSE)

The numerical problem was to make the maximum of one symmetric
function on the feasible region negative. Each variable is a product
of two unit directions. Start from the search for
[6999 contacts](../../../../angular/record/README.md). Extend the domain
up to $1-2/(4+h)$, clip the ordinary features at $1/2$ and add the
two excess features. Multiply the diagonal by $1-\beta$. The coupling
and the peak search use Alexey Kravatskiy's
[code](../../../../angular/record/kr/upper_bounds/). The file
[edges.cc](edges.cc) is a modified version of its edge search,
including the changes for weighted bounds. The Python and C++ search
routines also build on the [contact experiments](../../../../angular/).

These are the files for the last refinement of each example. Use a
C++ compiler with OpenMP, NumPy and SciPy. Run

~~~sh
bash repeat.sh fifth eighth twentieths
SOLVE=1 bash repeat.sh fifth eighth twentieths
~~~

The first run converts the three saved final outputs to the exact
inputs. The second runs the optimizer again from the three intermediate
states and compares the resulting uncompressed JSON byte for byte.
Each output matched here. Floating point results can vary across
machines. Neither run is needed to verify the proofs.

## Failure analysis and repair

[The solver](solve.py) alternates a quadratic step on matrix factors,
pair terms and prices with a search for maxima. The direction variables
are varied in angle space where the Gram constraints become linear.
The optimizer rotates and rescales the factors for conditioning. The
first search had an inconsistent number of trailing zero columns in a
temporary checkpoint, which changed the addressing of the projected
blocks in the floating peak search. The [reader](opt.py) now checks
the dimensions and pads the old format. The final searches used the
corrected dimensions.

Even then, some peaks escaped the numerical search. For example the
first line of [the fifth run](fifth/fix.log) records more than eleven
thousand unresolved cells in one sector. For each width the file
**source.npz** stores the optimization variables at that point. The
centers of cells reported under the diagnostic option of
[third.cpp](../third.cpp) were deduplicated and locally optimized by
[repair.py](repair.py) in sectors one and zero. The resulting points
are the array **points.npy**. The first lines of each **fix.log** show
the initial peak values before the final eleven steps. The number
of cells in a diagnostic run can depend on the execution schedule.

The marker **Matched** in the [replay](repeat.log) means that
[make.py](make.py) reproduced a particular input. Its job is to
write a conjectured witness in the basis used by the exact arithmetic.
For example it drops the highest four pair coefficients and rounds
the matrix entries. All signs, definiteness tests and subdivision
claims come from the separate verification.
