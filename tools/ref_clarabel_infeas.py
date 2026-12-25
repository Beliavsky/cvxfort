"""Reference values for test/test_clarabel_infeas.f90: near-infeasible conic problems.

The problems are the feasibility problems that cvxpy's DQCP bisection passes to Clarabel for
the quasiconvex programs of tools/ref_dgp_dqcp.py (captured by wrapping
clarabel.DefaultSolver): the queries just outside the feasible set, where the iterates of an
interior-point method head to infinity and only the homogeneous embedding detects (or fails
to detect) infeasibility.  Each captured problem is solved again with Python clarabel
(default settings, chordal decomposition disabled), and the problems whose solve is not a
quick success are kept: status other than Solved, or 10 or more iterations.

File format: "name n v1 ... vn" per line.  For each problem <p> (p1, p2, ...):
    <p>_dims        n m
    <p>_P, <p>_A    sparse matrices as triplets: rows, cols (1-based), vals (P: upper triangle)
    <p>_q, <p>_b    vectors
    <p>_cones       (kind, dim, alpha) per cone; kinds 1 zero, 2 nonneg, 3 soc, 4 exp, 5 pow,
                    7 psd_triangle (dim = order)
    <p>_status, <p>_iter   Clarabel status code and iteration count
    <p>_source      index of the quasiconvex program (see PROGRAMS)
nprob 1 <number of problems>

Run with c:/fortran/fskfolio/.venv/Scripts/python tools/ref_clarabel_infeas.py
"""
import os
import re
import warnings

import clarabel
import cvxpy as cp
import numpy as np
import scipy.sparse as sp

warnings.filterwarnings("ignore")

OUT = os.path.join(os.path.dirname(__file__), "..", "test", "reference_clarabel_infeas.txt")
STATUS = {
    "Unsolved": 0, "Solved": 1, "PrimalInfeasible": 2, "DualInfeasible": 3,
    "AlmostSolved": 4, "AlmostPrimalInfeasible": 5, "AlmostDualInfeasible": 6,
    "MaxIterations": 7, "MaxTime": 8, "NumericalError": 9, "InsufficientProgress": 10,
}

captured = []
_DefaultSolver = clarabel.DefaultSolver


class CapturingSolver:
    """clarabel.DefaultSolver recording its problem data"""

    def __init__(self, P, q, A, b, cones, settings):
        captured.append((sp.csc_matrix(P).copy(), np.array(q, dtype=float),
                         sp.csc_matrix(A).copy(), np.array(b, dtype=float), list(cones)))
        self._solver = _DefaultSolver(P, q, A, b, cones, settings)

    def __getattr__(self, name):
        return getattr(self._solver, name)


clarabel.DefaultSolver = CapturingSolver


def cone_codes(cones):
    """(kind, dim, alpha) of the cone objects (from their string form)"""
    out = []
    for c in cones:
        s = str(c)
        k = re.match(r"(?:Py)?(\w+?)ConeT\((.*)\)", s)
        name, arg = k.group(1), k.group(2)
        if name == "Zero":
            out.append((1, int(arg), 0.0))
        elif name == "Nonnegative":
            out.append((2, int(arg), 0.0))
        elif name == "SecondOrder":
            out.append((3, int(arg), 0.0))
        elif name == "Exponential":
            out.append((4, 3, 0.0))
        elif name == "Power":
            out.append((5, 3, float(arg)))
        elif name == "PSDTriangle":
            out.append((7, int(arg), 0.0))
        else:
            raise ValueError(s)
    return out


def tutorial():
    x = cp.Variable()
    y = cp.Variable(pos=True)
    return cp.Problem(cp.Minimize(-cp.sqrt(x) / y), [cp.exp(x) <= y])


def length():
    rng = np.random.default_rng(7)
    n, m = 10, 15
    A = rng.standard_normal((m, n))
    b = rng.standard_normal(m)
    x = cp.Variable(n)
    rmin = np.linalg.lstsq(A, b, rcond=None)[0]
    r0 = np.linalg.norm(A @ rmin - b)
    return cp.Problem(cp.Minimize(cp.length(x)),
                      [cp.norm(A @ x - b) <= r0 + 0.3 * (np.linalg.norm(b) - r0)])


def dist_ratio():
    x = cp.Variable(2)
    return cp.Problem(cp.Minimize(cp.dist_ratio(x, np.array([0.0, 0.0]), np.array([3.0, 0.0]))),
                      [x >= 1.0, x[0] <= 1.4])


def condition_number():
    A = cp.Variable((2, 2), PSD=True)
    return cp.Problem(cp.Minimize(cp.condition_number(A)), [
        A[0, 0] == 2.0, A[1, 1] == 3.0, A[0, 1] <= 2, A[0, 1] >= 1, A[1, 0] <= 2, A[1, 0] >= 1])


def gen_lambda_max():
    A0 = np.array([[2.0, 1.0], [1.0, 3.0]])
    A1 = np.array([[1.0, 0.0], [0.0, -1.0]])
    B0 = np.array([[2.0, 0.5], [0.5, 1.0]])
    x = cp.Variable()
    return cp.Problem(cp.Minimize(cp.gen_lambda_max(A0 + x * A1, B0)), [x >= -1, x <= 1])


def ratio():
    x = cp.Variable(nonneg=True)
    return cp.Problem(cp.Minimize((cp.square(x) + 1) / (x + 1)), [x <= 3])


PROGRAMS = [tutorial, length, dist_ratio, condition_number, gen_lambda_max, ratio]

lines = []


def put(name, v):
    v = np.atleast_1d(np.asarray(v, dtype=float)).ravel()
    lines.append(f"{name} {v.size} " + " ".join(repr(float(x)) for x in v))


def put_sparse(name, M):
    M = sp.coo_matrix(M)
    put(name + "_rows", M.row + 1)
    put(name + "_cols", M.col + 1)
    put(name + "_vals", M.data)


nprob = 0
for isrc, program in enumerate(PROGRAMS):
    captured.clear()
    program().solve(qcp=True, solver=cp.CLARABEL)
    kept = 0
    for P, q, A, b, cones in captured:
        settings = clarabel.DefaultSettings()
        settings.verbose = False
        settings.chordal_decomposition_enable = False
        Pu = sp.triu(P).tocsc()
        sol = _DefaultSolver(Pu, q, A, b, cones, settings).solve()
        status = str(sol.status)
        if status == "Solved" and sol.iterations < 10:
            continue
        nprob += 1
        kept += 1
        name = f"p{nprob}"
        put(name + "_dims", [A.shape[1], A.shape[0]])
        put_sparse(name + "_P", Pu)
        put(name + "_q", q)
        put_sparse(name + "_A", A)
        put(name + "_b", b)
        put(name + "_cones", [v for c in cone_codes(cones) for v in c])
        put(name + "_status", STATUS[status])
        put(name + "_iter", sol.iterations)
        put(name + "_source", isrc + 1)
        print(f"{name:5s} {program.__name__:17s} n={A.shape[1]:3d} m={A.shape[0]:3d} "
              f"{status:24s} iter={sol.iterations}")
    print(f"{program.__name__}: {len(captured)} solves, {kept} kept")
put("nprob", nprob)

with open(OUT, "w") as f:
    f.write("\n".join(lines) + "\n")
print(f"wrote {len(lines)} lines to {OUT}")
