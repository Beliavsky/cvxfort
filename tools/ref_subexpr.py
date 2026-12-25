"""Reference values for test/test_subexpr.f90: problems that repeat subexpressions, which
cvxpy 1.9.4's Dcp2Cone canonicalizes once (reductions/subexpr_cache.py), with CLARABEL.

Each repeated subexpression is built separately (distinct expression objects with the same
structure), so the sharing is structural, not by object identity.

Entries of test/reference_subexpr.txt:
    in_*          input data
    <p>_dims, <p>_A, <p>_b, <p>_q, <p>_P, <p>_offset, <p>_cones, <p>_status, <p>_value,
    <p>_x<k>, <p>_d<k>: as in tools/ref_core.py
    <p>_tstatus, <p>_tvalue, <p>_tx<k>, <p>_td<k>: the solution with tolerances 1e-10
Run with c:/fortran/fskfolio/.venv/Scripts/python tools/ref_subexpr.py
"""
import os

import cvxpy as cp
import numpy as np

OUT = os.path.join(os.path.dirname(__file__), "..", "test", "reference_subexpr.txt")
lines = []
TIGHT = dict(tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10, max_iter=500)
STATUS = {"optimal": 1, "infeasible": 2, "unbounded": 3, "optimal_inaccurate": 4}


def put(name, v):
    v = np.atleast_1d(np.asarray(v, dtype=float)).ravel(order="F")
    lines.append(f"{name} {v.size} " + " ".join(repr(float(x)) for x in v))


def put_mat(name, m):
    put(name, np.asarray(m, dtype=float).ravel(order="C").reshape(1, -1))


def dual_layout(c):
    if isinstance(c, cp.constraints.SOC):
        t, X = c.dual_value
        t = np.atleast_1d(t)
        X = np.asarray(X)
        if c.axis == 1:
            X = X.T
        X = X.reshape((-1, t.size), order="F")
        return np.vstack([t.reshape(1, -1), X]).ravel(order="F")
    if isinstance(c, (cp.constraints.ExpCone, cp.constraints.PowCone3D)):
        dv = [np.asarray(d).ravel(order="F") for d in c.dual_value[:3]]
        return np.vstack(dv).ravel(order="F")
    return np.asarray(c.dual_value).ravel(order="F")


def record(name, prob, variables, constraints, ignore_dpp=False):
    data, chain, inv = prob.get_problem_data(solver=cp.CLARABEL, ignore_dpp=ignore_dpp)
    A = data["A"]
    n = A.shape[1]
    put(name + "_dims", [n, A.shape[0]])
    put_mat(name + "_A", A.toarray())
    P = data["P"].toarray() if "P" in data else np.zeros((n, n))
    put_mat(name + "_P", P)
    put(name + "_b", data["b"])
    put(name + "_q", data["c"])
    put(name + "_offset", inv[-1]["offset"])
    dims = data["dims"]
    cones = []
    if dims.zero:
        cones += [1, dims.zero, 0]
    if dims.nonneg:
        cones += [2, dims.nonneg, 0]
    for d in dims.soc:
        cones += [3, d, 0]
    for d in dims.psd:
        cones += [7, d, 0]
    for _ in range(dims.exp):
        cones += [4, 3, 0]
    for a in dims.p3d:
        cones += [5, 3, a]
    put(name + "_cones", cones)
    prob.solve(solver=cp.CLARABEL, ignore_dpp=ignore_dpp)
    put(name + "_status", STATUS[prob.status])
    put(name + "_value", prob.value)
    for k, v in enumerate(variables):
        put(f"{name}_x{k + 1}", np.asarray(v.value))
    for k, c in enumerate(constraints):
        put(f"{name}_d{k + 1}", dual_layout(c))
    prob.solve(solver=cp.CLARABEL, ignore_dpp=ignore_dpp, **TIGHT)
    put(name + "_tstatus", STATUS[prob.status])
    put(name + "_tvalue", prob.value)
    for k, v in enumerate(variables):
        put(f"{name}_tx{k + 1}", np.asarray(v.value))
    for k, c in enumerate(constraints):
        put(f"{name}_td{k + 1}", dual_layout(c))


rng = np.random.default_rng(77)
A3 = rng.standard_normal((3, 2))
b3 = rng.standard_normal(3)
Abig = rng.standard_normal((10, 8))      # more than 64 entries: keyed by its source array
bbig = rng.standard_normal(10)
a3 = np.array([0.5, -0.3, 1.2])
c2 = np.array([0.4, -0.2])
Pq = np.array([[2.0, 0.3, 0.1], [0.3, 1.5, -0.2], [0.1, -0.2, 1.0]])
Pd = np.array([[1.0, 0.4, 0.0], [0.4, 2.0, -0.3], [0.0, -0.3, 3.0]])   # conic path: LDL
qv = np.array([-1.0, 0.5, 0.3])
put_mat("in_A3", A3)
put("in_b3", b3)
put_mat("in_Abig", Abig)
put("in_bbig", bbig)
put("in_a3", a3)
put("in_c2", c2)
put_mat("in_Pq", Pq)
put_mat("in_Pd", Pd)
put("in_qv", qv)

# 1. log(x) twice in the objective and once in a constraint: one exponential cone per entry
x = cp.Variable(3)
cons = [cp.sum(x) == 3, cp.log(x) >= -1, x[0] <= 0.5]
record("log2", cp.Problem(cp.Maximize(cp.sum(cp.log(x)) + cp.sum(cp.log(x))), cons),
       [x], cons)

# 2. min(y) in the objective and inside ptp(y) in a constraint (quadratic objective: min is
#    not affected by affine_above and is shared across the two contexts)
y = cp.Variable(4)
cons = [cp.ptp(y) <= 1, cp.sum(y) == 2, y <= np.array([0.2, 10.0, 10.0, 10.0])]
record("ptp", cp.Problem(cp.Maximize(cp.min(y) - 0.1 * cp.sum_squares(y)), cons), [y], cons)

# 3. norms repeated in the objective and in constraints (small constant data: by value)
x = cp.Variable(2)
cons = [cp.norm(A3 @ x - b3, 2) <= 5, cp.norm(x, 1) <= 3]
record("norms", cp.Problem(cp.Minimize(cp.norm(A3 @ x - b3, 2) + cp.norm(x, 1)), cons),
       [x], cons)

# 4. a large constant (10 x 8) repeated: the same source array
x = cp.Variable(8)
cons = [cp.norm(Abig @ x - bbig, 2) <= 10, cp.norm(x, 1) <= 2]
record("normbig", cp.Problem(cp.Minimize(cp.norm(Abig @ x - bbig, 2)
                                         + 0.1 * cp.norm(x, 1)), cons), [x], cons)

# 5. quad_form and sum_squares repeated: quadratic path in the objective (shared there),
#    conic path in the constraints (shared there, not with the objective)
x = cp.Variable(3)
cons = [cp.quad_form(x, Pd) <= 2, cp.quad_form(x, Pd) + cp.sum(x) <= 3,
        cp.sum_squares(x - a3) + cp.sum_squares(x - a3) <= 4]
obj = (cp.quad_form(x, Pq) + 0.5 * cp.quad_form(x, Pq) + cp.sum_squares(x - a3)
       + cp.sum_squares(x - a3) + 0.2 * cp.quad_form(x, Pd) + qv @ x)
record("qf", cp.Problem(cp.Minimize(obj), cons), [x], cons)

# 6. huber (default M: a constant keyed by value) in the objective and a constraint
x = cp.Variable(3)
cons = [cp.sum(cp.huber(x - a3)) <= 3, cp.huber(x - a3) <= 2]
record("huber", cp.Problem(cp.Minimize(cp.sum(cp.huber(x - a3)) + cp.sum(cp.huber(x - a3))
                                       - cp.sum(x)), cons), [x], cons)

# 7. repeated affine subtrees under exp, abs and cumsum
x = cp.Variable(2)
cons = [cp.exp(A3 @ x + b3) <= 5, cp.sum(cp.abs(x - c2)) <= 2, cp.abs(x - c2) <= 1.5,
        cp.cumsum(x) <= 2, cp.cumsum(x) >= -2]
record("affine", cp.Problem(cp.Minimize(cp.sum(cp.exp(A3 @ x + b3)) - cp.sum(x)), cons),
       [x], cons)

# 8. loggamma (two log(x) inside) and a separate log(x): all three shared
x = cp.Variable(2)
cons = [cp.sum(x) == 5]
record("lgam", cp.Problem(cp.Minimize(cp.sum(cp.loggamma(x)) - cp.sum(cp.log(x))), cons),
       [x], cons)

# 9. parameters (DPP: keyed by parameter id).  p and q have equal values: shared only with
#    ignore_dpp (EvalParams turns them into equal constants)
pv = np.array([1.0, -0.5])
p = cp.Parameter(2, value=pv)
q = cp.Parameter(2, value=pv)
r = cp.Parameter(nonneg=True, value=2.0)
x = cp.Variable(2)


def dpp_problem():
    cons = [cp.norm(x - p, 2) <= 1, cp.norm(x - q, 2) <= 1.5, cp.sum(x) == 1]
    obj = (cp.norm(x - p, 2) + cp.norm(x - q, 2) - cp.sum(cp.log(x + r))
           - cp.sum(cp.log(x + r)))
    return cp.Problem(cp.Minimize(obj), cons), cons


prob, cons = dpp_problem()
record("dpp", prob, [x], cons)
prob, cons = dpp_problem()
record("dppi", prob, [x], cons, ignore_dpp=True)
# new parameter values (the DPP problem's data are re-evaluated without canonicalizing)
pv2 = np.array([0.8, 0.1])
qv2 = np.array([0.2, 0.6])
put("in_pv2", pv2)
put("in_qv2", qv2)
p.value = pv2
q.value = qv2
r.value = 3.0
prob, cons = dpp_problem()
record("dpp2", prob, [x], cons)

with open(OUT, "w") as f:
    f.write("\n".join(lines) + "\n")
print("wrote", OUT, len(lines), "entries")
