"""Reuse the simplex basis across positive-square and sign cuts."""

import numpy as np
from scipy.sparse import csr_matrix
import highspy as hi


class Pivot:
    def __init__(self, obj, eq, bounds, tol=2e-9):
        h = self.h = hi.Highs()
        h.setOptionValue("output_flag", False)
        h.setOptionValue("threads", 1)
        h.setOptionValue("primal_feasibility_tolerance", tol)
        h.setOptionValue("dual_feasibility_tolerance", tol)
        h.setOptionValue("small_matrix_value", 1e-12)
        lo = np.array([-hi.kHighsInf if a is None else a for a, b in bounds])
        up = np.array([hi.kHighsInf if b is None else b for a, b in bounds])
        h.addCols(len(obj), obj, lo, up, 0, [], [], [])
        if eq is not None:
            self.rows(np.atleast_2d(eq), 1.0, 1.0)
        self.count = 0

    def rows(self, m, lo, hi0):
        sp = csr_matrix(m)
        h = self.h
        h.addRows(
            m.shape[0],
            np.full(m.shape[0], lo),
            np.full(m.shape[0], hi0),
            sp.nnz,
            sp.indptr,
            sp.indices,
            sp.data,
        )

    def minimize(self, mat):
        h = self.h
        self.rows(mat[self.count :], -hi.kHighsInf, 0.0)
        self.count = mat.shape[0]
        h.run()
        if h.getModelStatus() != hi.HighsModelStatus.kOptimal:
            h.clearSolver()
            h.run()
        if h.getModelStatus() != hi.HighsModelStatus.kOptimal:
            raise RuntimeError(h.modelStatusToString(h.getModelStatus()))
        return h.getObjectiveValue(), np.array(h.getSolution().col_value)
