# Two short shells in dimension sixteen

Read [six.pdf](six.pdf) for a candidate proof. The hypothesis on the centers of unit balls is that every squared distance below 12 between distinct centers belongs to {4,6,8,10}. The bound is sharp for the average linear combination of shell counts at squared distances four and six. The argument in this note treats just the first two shells.

The proof uses the elementary frame argument of [ten.pdf](../ten/ten.pdf). The examples in [layers.pdf](../../layers/layers.pdf) are optional background.

Run from this directory, without Python optimization.

```sh
python full.py
python verify.py
python cross.py
```

The first two files cover the complete contact set and remaining cases respectively. The third is a separate implementation covering all the arithmetic tests. Only `verify.py` needs python-flint (tested with 0.9.0). The common input is `table.json`, reproducing Table 1 with null for unspecified entries.

The numerical search with affine reconstruction is optional. It uses python-flint, NumPy, SciPy and CVXPY. Run `python search.py` for one numerical solve. The final output line of `search.log` is the input table. Different solver versions can affect the search.

The earlier [notes](full.md) and logs preserve the development of the argument.

The later [four-distance paper](../twelve/twelve.pdf) combines the contact estimates with a signed reflection argument to give a candidate sharp density bound with squared cutoff 12.
