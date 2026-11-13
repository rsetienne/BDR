"""SciPy solvers for the master equation of the BDR package (optional, used through the R package reticulate).

The master equation between two nodes of a network is a linear system with a constant matrix,

    dQ/dt = A Q,    (A Q)[i] = dg[i] Q[i] + sum_t C[i, t] Q[S[i, t]].

R builds the arrays of this equation (dg, S and C; see BDR_rhs_setup in R/bdr_loglik_net.R).  S and C have d rows and one
column for every term of the equation; S counts from 1 (the R convention) and a state that has no source in a term has
C = 0.  R sends only the entries of C that are not zero: their values `vals`, the source states `cols` (the entries of S,
counted from 1) and the destination states `rows` (the row numbers, counted from 0).

Operator(dg, cols, vals, rows) turns them into a sparse matrix once.  Operator.propagate(q, dt, method, rtol, atol) returns
exp(A dt) q, computed with one of the methods of SciPy:

    "dop853"        scipy.integrate.solve_ivp, method "DOP853" (explicit Runge-Kutta of order 8, step size control with
                    the tolerances rtol and atol)
    "expm_multiply" scipy.sparse.linalg.expm_multiply (the action of the matrix exponential on q, to rounding error;
                    the tolerances rtol and atol are not used)
"""

import numpy as np
import scipy.sparse as sp
from scipy.integrate import solve_ivp
from scipy.sparse.linalg import expm_multiply

METHODS = ("dop853", "expm_multiply")


class Operator:
    """The generator matrix A of the master equation, as a sparse matrix."""

    def __init__(self, dg, cols, vals, rows):
        dg = np.atleast_1d(np.asarray(dg, dtype=float))
        d = dg.shape[0]
        cols = np.atleast_1d(np.asarray(cols)).astype(np.int64).reshape(-1)
        vals = np.atleast_1d(np.asarray(vals, dtype=float)).reshape(-1)
        rows = np.atleast_1d(np.asarray(rows)).astype(np.int64).reshape(-1)
        if not (cols.shape == vals.shape == rows.shape):
            raise ValueError("cols, vals and rows must have the same length")
        if cols.size and (cols.min() < 1 or cols.max() > d or rows.min() < 0 or rows.max() >= d):
            raise ValueError("a state number is outside 1..%d" % d)
        off = sp.coo_matrix((vals, (rows, cols - 1)), shape=(d, d))
        # entries with the same row and column (the same source in two terms) are added by tocsr()
        self.A = (off.tocsr() + sp.diags(dg, format="csr")).tocsr()
        self.d = d

    def propagate(self, q, dt, method="dop853", rtol=1e-10, atol=1e-14):
        q = np.atleast_1d(np.asarray(q, dtype=float))
        if q.shape[0] != self.d:
            raise ValueError("q has %d elements, the operator has %d states" % (q.shape[0], self.d))
        dt = float(dt)
        if dt <= 0.0:
            return q
        if method == "dop853":
            sol = solve_ivp(lambda t, x: self.A @ x, (0.0, dt), q, method="DOP853",
                            rtol=float(rtol), atol=float(atol))
            if not sol.success:
                raise RuntimeError("scipy solve_ivp (DOP853) failed: " + str(sol.message))
            return np.asarray(sol.y[:, -1], dtype=float)
        if method == "expm_multiply":
            return np.asarray(expm_multiply(self.A * dt, q), dtype=float)
        raise ValueError("unknown method '%s'; use one of %s" % (method, ", ".join(METHODS)))


def versions():
    """The versions of Python, NumPy and SciPy, for messages."""
    import sys
    import scipy
    return "Python %s, NumPy %s, SciPy %s" % (sys.version.split()[0], np.__version__, scipy.__version__)
