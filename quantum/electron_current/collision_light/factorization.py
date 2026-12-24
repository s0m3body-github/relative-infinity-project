"""Optional SuiteSparse factorization for large complex radial systems."""

import numpy as np


class UMFPACK:
    def __init__(self, matrix):
        from cvxopt import spmatrix, umfpack

        coo = matrix.tocoo()
        self.matrix = spmatrix(coo.data, coo.row, coo.col, size=coo.shape, tc="z")
        self.factor = umfpack.numeric(self.matrix, umfpack.symbolic(self.matrix))

    def solve(self, rhs):
        from cvxopt import matrix, umfpack

        block = matrix(np.asfortranarray(rhs), tc="z")
        umfpack.solve(self.matrix, self.factor, block)
        return np.asarray(block).reshape(rhs.shape, order="F")
