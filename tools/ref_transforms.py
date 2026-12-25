"""Reference values for test/test_transforms.f90: cvxpy 1.9.4's transforms (scalarize:
weighted_sum, max, log_sum_exp, targets_and_priorities; indicator) with CLARABEL.

Entries of test/reference_transforms.txt:
    in_*          input data
    <p>_dims, <p>_A, <p>_b, <p>_q, <p>_P, <p>_offset, <p>_cones, <p>_status, <p>_value,
    <p>_x<k>, <p>_d<k>, <p>_t*: as in tools/ref_subexpr.py
    <p>_sense     1 for Minimize, -1 for Maximize (the scalarized objective)
Run with c:/fortran/fskfolio/.venv/Scripts/python tools/ref_transforms.py
"""
import os

import cvxpy as cp
import numpy as np

OUT = os.path.join(os.path.dirname(__file__), "..", "test", "reference_transforms.txt")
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


from cvxpy.transforms import indicator, scalarize

A = np.array([[1.0, 2.0, 0.0], [0.5, -1.0, 1.5], [0.0, 1.0, 1.0], [2.0, 0.0, -1.0]])
b = np.array([1.0, -0.5, 2.0, 0.3])
c = np.array([1.0, -2.0, 0.5])
put_mat("in_A", A)
put("in_b", b)
put("in_c", c)


def rec(name, obj, variables, cons):
    put(name + "_sense", 1 if isinstance(obj, cp.Minimize) else -1)
    record(name, cp.Problem(obj, cons), variables, cons)


# 1. weighted sum of two minimizations
x = cp.Variable(3)
objs = [cp.Minimize(cp.sum_squares(A @ x - b)), cp.Minimize(cp.norm(x, 1))]
cons = [x >= -1]
rec("ws", scalarize.weighted_sum(objs, [1.0, 0.5]), [x], cons)
# 2. weighted sum mixing a maximization with a negative weight
x = cp.Variable(3)
objs = [cp.Minimize(cp.norm(A @ x - b, 2)), cp.Maximize(cp.sum(cp.log(x + 2)))]
cons = [cp.sum(x) <= 1]
rec("wsmix", scalarize.weighted_sum(objs, [1.0, -0.3]), [x], cons)
# 3. max
x = cp.Variable(3)
objs = [cp.Minimize(cp.sum_squares(A @ x - b)), cp.Minimize(cp.norm(x - 1, 2)),
        cp.Maximize(-cp.abs(x[0] + x[1]))]
cons = [x <= 2]
rec("smax", scalarize.max(objs, [1.0, 2.0, -1.5]), [x], cons)
# 4. log_sum_exp with gamma
x = cp.Variable(3)
objs = [cp.Minimize(cp.sum_squares(A @ x - b)), cp.Minimize(cp.norm(x, 1))]
cons = [x >= -1, x <= 1]
rec("slse", scalarize.log_sum_exp(objs, [1.0, 0.5], gamma=2.0), [x], cons)
# 5. targets and priorities (no limits), a negative priority on a maximization
x = cp.Variable(3)
objs = [cp.Minimize(cp.sum_squares(A @ x - b)), cp.Maximize(c @ x), cp.Minimize(cp.norm(x, 1))]
cons = [cp.norm(x, 2) <= 2]
rec("tp", scalarize.targets_and_priorities(objs, [1.0, -0.5, 2.0], [0.5, 1.0, 0.8]), [x],
    cons)
# 6. targets and priorities with limits (indicators) and off_target
x = cp.Variable(3)
objs = [cp.Minimize(cp.sum_squares(A @ x - b)), cp.Minimize(cp.norm(x, 1))]
cons = [x >= -2]
rec("tpl", scalarize.targets_and_priorities(objs, [1.0, 3.0], [1.0, 0.5], limits=[6.0, 1.5],
                                            off_target=1e-3), [x], cons)
# 7. all maximizations
x = cp.Variable(3)
objs = [cp.Maximize(cp.sum(cp.log(x + 1))), cp.Maximize(c @ x)]
cons = [cp.sum(x) <= 2, x <= 1.5]
rec("tpmax", scalarize.targets_and_priorities(objs, [1.0, 0.2], [0.5, 1.0],
                                              limits=[-1.0, -2.0]), [x], cons)
# 8. indicator in the objective, with a nonlinear constraint
x = cp.Variable(3)
cons = [x <= 0.8]
obj = cp.Minimize(c @ x + indicator([cp.norm(x, 2) <= 1, x >= -0.5, cp.sum(x) == 0.2]))
rec("ind", obj, [x], cons)
xv = np.array([0.1, 0.2, -0.1])
put("indv_x", xv)
for k, xx in enumerate([xv, np.array([2.0, 0.0, 0.0]), np.array([0.2, 0.0, 0.0])]):
    x.value = xx
    v = indicator([cp.norm(x, 2) <= 1, x >= -0.5, cp.sum(x) == 0.2]).value
    put(f"indv_{k + 1}", 1.0 if np.isinf(v) else v)

with open(OUT, "w") as f:
    f.write("\n".join(lines) + "\n")
print("wrote", OUT, len(lines), "entries")
