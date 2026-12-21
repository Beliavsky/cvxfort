"""Reference values for test/test_atoms_soc.f90: the piecewise-linear, norm and power atoms
(cvf_atoms_pwl, cvf_atoms_norm, cvf_atoms_power) against cvxpy 1.9.4 with CLARABEL.

test/reference_atoms_soc.txt holds
    e_<name>_val   value of an expression on fixed data (column-major)
    e_<name>_dcp   (curvature, sign) codes: curvature 1 constant, 2 affine, 3 convex,
                   4 concave, 5 unknown; sign 1 nonneg, 2 nonpos, 3 zero, 4 unknown
and for each problem <p> the entries of tools/ref_core.py (problem data, status, value,
variable values, dual values).
Run with c:/fortran/fskfolio/.venv/Scripts/python tools/ref_atoms_soc.py
"""
import os

import cvxpy as cp
import numpy as np

OUT = os.path.join(os.path.dirname(__file__), "..", "test", "reference_atoms_soc.txt")
lines = []
STATUS = {"optimal": 1, "infeasible": 2, "unbounded": 3, "optimal_inaccurate": 4}
CURV = {"CONSTANT": 1, "AFFINE": 2, "CONVEX": 3, "CONCAVE": 4, "UNKNOWN": 5}
SIGN = {"NONNEGATIVE": 1, "NONPOSITIVE": 2, "ZERO": 3, "UNKNOWN": 4}


def put(name, v):
    v = np.atleast_1d(np.asarray(v, dtype=float)).ravel()
    lines.append(f"{name} {v.size} " + " ".join(repr(float(x)) for x in v))


def put_mat(name, m):
    put(name, np.asarray(m, dtype=float).ravel(order="C"))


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


def record(name, prob, variables, constraints):
    data, chain, inv = prob.get_problem_data(solver=cp.CLARABEL)
    A = data["A"].toarray()
    n = A.shape[1]
    put(name + "_dims", [n, A.shape[0]])
    put_mat(name + "_A", A)
    put(name + "_b", data["b"])
    put(name + "_q", data["c"])
    P = data["P"].toarray() if "P" in data else np.zeros((n, n))
    put_mat(name + "_P", P)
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
    prob.solve(solver=cp.CLARABEL)
    put(name + "_status", STATUS[prob.status])
    put(name + "_value", prob.value)
    for k, v in enumerate(variables):
        put(f"{name}_x{k + 1}", np.asarray(v.value).ravel(order="F"))
    for k, c in enumerate(constraints):
        put(f"{name}_d{k + 1}", dual_layout(c))


def expr(name, e):
    put(f"e_{name}_val", np.asarray(e.value, dtype=float).ravel(order="F"))
    put(f"e_{name}_dcp", [CURV[e.curvature], SIGN[e.sign]])


# ---------------------------------------------------------------------------------------
# values and DCP classification on fixed data
xv = np.array([1.5, -2.0, 0.5, 3.0])
pv = np.array([0.5, 2.0, 1.5, 3.0])
Xv = np.array([[1.0, -2.0, 0.5, 4.0], [-1.5, 3.0, 2.0, -0.5], [2.5, 0.0, -3.0, 1.0]])
Pv = np.array([[1.0, 2.0, 0.5, 4.0], [1.5, 3.0, 2.0, 0.5], [2.5, 1.0, 3.0, 1.0]])
x = cp.Variable(4)
p = cp.Variable(4, nonneg=True)
X = cp.Variable((3, 4))
Pm = cp.Variable((3, 4), nonneg=True)
x.value, p.value, X.value, Pm.value = xv, pv, Xv, Pv

expr("abs", cp.abs(x))
expr("pos", cp.pos(x))
expr("neg", cp.neg(x))
expr("maximum", cp.maximum(x, -x, 0.5))
expr("minimum", cp.minimum(x, 1.0))
expr("max", cp.max(x))
expr("min_ax0", cp.min(X, axis=0))
expr("max_ax1", cp.max(X, axis=1))
expr("sum_largest", cp.sum_largest(x, 2.5))
expr("sum_smallest", cp.sum_smallest(X, 3))
expr("sum_largest_ax0", cp.sum_largest(X, 2, axis=0))
expr("cummax", cp.cummax(x))
expr("cummax_ax1", cp.cummax(X, axis=1))
expr("dotsort", cp.dotsort(x, np.array([3.0, 1.0, -2.0])))
expr("ptp_ax0", cp.ptp(X, axis=0))
expr("cvar", cp.cvar(x, 0.5))
expr("scalene", cp.scalene(x, 2.0, 3.0))
expr("norm1", cp.norm1(X))
expr("norm1_ax1", cp.norm1(X, axis=1))
expr("norm_inf", cp.norm_inf(x))
expr("norm_inf_ax0", cp.norm_inf(X, axis=0))
expr("pnorm3", cp.pnorm(x, 3))
expr("pnorm15", cp.pnorm(x, 1.5))
expr("pnorm05", cp.pnorm(p, 0.5))
expr("pnormm2", cp.pnorm(p, -2))
expr("norm2", cp.norm2(x))
expr("norm2_ax0", cp.norm(X, 2, axis=0))
expr("norm_fro", cp.norm(X, "fro"))
expr("norm_mat1", cp.norm(X, 1))
expr("norm_matinf", cp.norm(X, np.inf))
expr("mixed_norm", cp.mixed_norm(X, 2, 1))
expr("tv1", cp.tv(x))
expr("tv2", cp.tv(X))
expr("power3", cp.power(p, 3))
expr("power2", cp.power(x, 2))
expr("power07", cp.power(p, 0.7))
expr("powerm15", cp.power(p, -1.5))
expr("sqrt", cp.sqrt(p))
expr("inv_pos", cp.inv_pos(p))
expr("square", cp.square(x))
expr("huber", cp.huber(x, 1.0))
expr("huber2", cp.huber(x, 2.0))
expr("geo_mean", cp.geo_mean(p))
expr("geo_mean_w", cp.geo_mean(p, [1, 2, 3, 0]))
expr("geo_mean_f", cp.geo_mean(p, [0.3, 0.2, 0.4, 0.1]))
expr("geo_mean_ax0", cp.geo_mean(Pm, axis=0))
expr("geo_mean_ax1", cp.geo_mean(Pm, axis=1))
expr("harmonic_mean", cp.harmonic_mean(p))
expr("inv_prod", cp.inv_prod(p))
expr("power3x", cp.power(x, 3))
# compositions (DCP rules)
expr("sqrt_abs", cp.sqrt(cp.abs(x)))
expr("square_abs", cp.square(cp.abs(x)))
expr("abs_square", cp.abs(cp.square(x)))
expr("square_negabs", cp.square(-cp.abs(x)))
expr("geo_sqrt", cp.geo_mean(cp.sqrt(p)))
expr("invpos_sqrt", cp.inv_pos(cp.sqrt(p)))
expr("min_sqrt", cp.minimum(x, cp.sqrt(p)))
expr("pnorm_abs", cp.pnorm(cp.abs(x), 3))
expr("dotsort_abs", cp.dotsort(cp.abs(x), np.array([1.0, 2.0])))
expr("dotsort_neg", cp.dotsort(x, np.array([-1.0, -2.0])))
expr("max_neg", cp.max(-p))
expr("power4_abs", cp.power(cp.abs(x), 4))
expr("power3_abs", cp.power(cp.abs(x), 3))
expr("sum_largest_sqrt", cp.sum_largest(cp.sqrt(p), 2))
expr("huber_abs", cp.huber(cp.abs(x)))
expr("norm1_neg", cp.norm1(-p))

# ---------------------------------------------------------------------------------------
rng = np.random.default_rng(20261221)

# 1. Lasso: least squares with an l1 penalty
A = rng.normal(size=(10, 5))
b = rng.normal(size=10)
put_mat("lasso_in_A", A)
put("lasso_in_b", b)
x = cp.Variable(5)
cons = [cp.sum(x) <= 2]
record("lasso", cp.Problem(cp.Minimize(cp.sum_squares(A @ x - b) + 0.5 * cp.norm1(x)), cons),
       [x], cons)

# 2. robust regression with huber (quadratic path)
A = rng.normal(size=(12, 3))
b = A @ np.array([1.0, -2.0, 0.5]) + 0.1 * rng.normal(size=12)
b[[2, 7]] += np.array([5.0, -6.0])
put_mat("huber_in_A", A)
put("huber_in_b", b)
x = cp.Variable(3)
record("huber", cp.Problem(cp.Minimize(cp.sum(cp.huber(A @ x - b, 1.0)))), [x], [])

# 3. huber in a constraint (conic path)
c = rng.normal(size=4)
x0 = rng.normal(size=4)
put("hubc_in_c", c)
put("hubc_in_x0", x0)
x = cp.Variable(4)
cons = [cp.sum(cp.huber(x - x0, 0.5)) <= 1, x >= -3]
record("hubc", cp.Problem(cp.Minimize(c @ x), cons), [x], cons)

# 4. Chebyshev center of a polyhedron (norm2 of constants), and norm2 of a variable
Ap = rng.normal(size=(6, 2))
bp = rng.uniform(1, 2, 6)
put_mat("cheb_in_A", Ap)
put("cheb_in_b", bp)
xc = cp.Variable(2)
r = cp.Variable()
cons = [Ap[i] @ xc + r * cp.norm(Ap[i], 2) <= bp[i] for i in range(6)]
cons += [cp.norm2(xc) <= 0.3]
record("cheb", cp.Problem(cp.Maximize(r), cons), [xc, r], cons)

# 5. SOC with axis: sums of column and row norms
C = rng.normal(size=(3, 4))
put_mat("socax_in_C", C)
X = cp.Variable((3, 4))
cons = [X[0, 0] >= 1, cp.sum(X) == 2]
obj = cp.Minimize(cp.sum(cp.norm(X - C, 2, axis=0)) + cp.sum(cp.norm(X, 2, axis=1)))
record("socax", cp.Problem(obj, cons), [X], cons)

# 6. max-min fairness (with a small quadratic regularization for uniqueness)
A = rng.uniform(0.5, 2.0, size=(4, 3))
put_mat("maxmin_in_A", A)
x = cp.Variable(3, nonneg=True)
cons = [cp.sum(x) == 1]
record("maxmin", cp.Problem(cp.Maximize(cp.min(A @ x) - 0.01 * cp.sum_squares(x)), cons),
       [x], cons)

# 7. geometric mean maximization, integer and float weights, along an axis
a = rng.uniform(0.5, 1.5, 3)
put("geo_in_a", a)
x = cp.Variable(3)
cons = [a @ x <= 1, x >= 0]
record("geo", cp.Problem(cp.Maximize(cp.geo_mean(x, [1, 2, 3])), cons), [x], cons)
x = cp.Variable(3)
cons = [a @ x <= 1]
record("geof", cp.Problem(cp.Maximize(cp.geo_mean(x, [0.3, 0.2, 0.5])), cons), [x], cons)
X = cp.Variable((3, 2))
cons = [cp.sum(X, axis=0) <= np.array([1.0, 2.0]), X <= 1.5]
record("geoax", cp.Problem(cp.Maximize(cp.sum(cp.geo_mean(X, axis=0))), cons), [X], cons)

# 8. total variation denoising, 1-d and 2-d
y = np.repeat([0.0, 1.0, -0.5], 4) + 0.2 * rng.normal(size=12)
put("tv1_in_y", y)
x = cp.Variable(12)
record("tv1", cp.Problem(cp.Minimize(cp.sum_squares(x - y) + 0.5 * cp.tv(x))), [x], [])
Y = np.kron(np.array([[1.0, 0.0], [0.0, 1.0]]), np.ones((2, 2)))[:, :3]
Y = np.hstack([Y, np.ones((4, 2))]) + 0.2 * rng.normal(size=(4, 5))
put_mat("tv2_in_Y", Y)
X = cp.Variable((4, 5))
record("tv2", cp.Problem(cp.Minimize(cp.sum_squares(X - Y) + 0.3 * cp.tv(X))), [X], [])

# 9. p-norms (rational approximation; then power cones)
A = rng.normal(size=(6, 3))
b = rng.normal(size=6)
put_mat("pn_in_A", A)
put("pn_in_b", b)
for name, approx in (("pn", True), ("pnx", False)):
    x = cp.Variable(3)
    cons = [cp.sum(x) == 1, cp.pnorm(x, 1.5, approx=approx) <= 2]
    obj = cp.Minimize(cp.pnorm(A @ x - b, 3, approx=approx))
    record(name, cp.Problem(obj, cons), [x], cons)

# 10. concave p-norms and the harmonic mean
a = rng.uniform(0.5, 1.5, 4)
put("pnc_in_a", a)
for name, approx in (("pnc", True), ("pncx", False)):
    x = cp.Variable(4)
    cons = [a @ x <= 1, x >= 0]
    obj = cp.Maximize(cp.pnorm(x, 0.5, approx=approx) + cp.pnorm(x, -1, approx=approx)
                      - 0.01 * cp.sum_squares(x))
    record(name, cp.Problem(obj, cons), [x], cons)
x = cp.Variable(4)
cons = [a @ x <= 1]
record("hmean", cp.Problem(cp.Maximize(cp.harmonic_mean(x) + 0.5 * cp.sum(cp.sqrt(x))), cons),
       [x], cons)

# 11. powers: p > 1, 0 < p < 1, p < 0, approximated (SOC) and exact (power cones)
c = rng.uniform(0.5, 1.5, 4)
put("pow_in_c", c)
for name, approx in (("pow", True), ("powx", False)):
    x = cp.Variable(4)
    cons = [cp.sum(x) <= 3, cp.power(x[0], 2.5, approx=approx) <= 2]
    obj = cp.Minimize(cp.sum(cp.power(x, 3, approx=approx)) + c @ cp.power(x, -1.5, approx=approx)
                      - cp.sum(cp.power(x, 0.7, approx=approx)) + cp.sum(cp.inv_pos(x)))
    record(name, cp.Problem(obj, cons), [x], cons)

# 12. square and sqrt: square in the objective (quadratic path) and in a constraint (SOC)
A = rng.normal(size=(5, 3))
b = rng.normal(size=5)
put_mat("sq_in_A", A)
put("sq_in_b", b)
x = cp.Variable(3)
cons = [cp.sum(cp.square(x)) <= 2, cp.sqrt(x[0] + 2) >= 1.2]
record("sq", cp.Problem(cp.Minimize(cp.sum(cp.square(A @ x - b)) + cp.square(x[1])), cons),
       [x], cons)

# 13. inverse product and geometric mean of a matrix
x = cp.Variable(3)
cons = [cp.sum(x) <= 3]
record("invprod", cp.Problem(cp.Minimize(cp.inv_prod(x) + 0.1 * cp.sum(x)), cons), [x], cons)

# 14. piecewise-linear atoms on vectors
c1 = rng.normal(size=5)
c2 = rng.normal(size=5)
c3 = rng.normal(size=5)
w = np.array([2.0, 1.0, 1.0, -0.5])
put("pwl_in_c1", c1)
put("pwl_in_c2", c2)
put("pwl_in_c3", c3)
x = cp.Variable(5)
y = cp.Variable(5)
# (no atom appears twice with the same argument: cvxpy 1.9.4 canonicalizes structurally
# identical subtrees once, cvxfort only identical nodes)
obj = (cp.norm1(x - c1) + cp.sum(cp.pos(y - c2)) + 2 * cp.sum(cp.neg(y)) + cp.max(x)
       - cp.min(2 * y) + cp.sum_largest(x, 2.5) - cp.sum_smallest(y, 2) + cp.cvar(x - y, 0.6)
       + cp.norm_inf(x + y) + 0.1 * cp.sum_squares(x) + 0.1 * cp.sum_squares(y))
cons = [cp.sum(x) + cp.sum(y) == 1, cp.maximum(x, y, c3) <= 2, cp.minimum(x, y) >= -2,
        cp.scalene(x, 1.0, 2.0) <= 3, cp.ptp(y) <= 1.5, cp.dotsort(x, w) <= 2,
        cp.cummax(y) <= 2, cp.abs(x - y) <= 1.5]
record("pwl", cp.Problem(cp.Minimize(obj), cons), [x, y], cons)

# 15. piecewise-linear atoms of a matrix along axes
C = rng.normal(size=(3, 4))
put_mat("pwlax_in_C", C)
X = cp.Variable((3, 4))
obj = (cp.sum(cp.max(X, axis=0)) - cp.sum(cp.min(X, axis=0)) + cp.sum(cp.sum_largest(X, 2, axis=0))
       + cp.sum(cp.norm_inf(X, axis=1)) + cp.sum(cp.norm1(X, axis=0)) + cp.sum(cp.ptp(X, axis=1))
       + 0.1 * cp.sum_squares(X - C))
cons = [cp.cummax(X, axis=1) <= 2, cp.cummax(X, axis=0) <= 2, cp.sum(X) == 1,
        cp.max(X, axis=0, keepdims=True) <= 3, cp.sum_smallest(X, 2, axis=1) >= -3]
record("pwlax", cp.Problem(cp.Minimize(obj), cons), [X], cons)

# 16. matrix norms and mixed norms
C = rng.normal(size=(3, 3))
put_mat("mnorm_in_C", C)
X = cp.Variable((3, 3))
obj = (cp.norm(X - C, "fro") + cp.norm(X, 1) + cp.norm(X, np.inf) + cp.mixed_norm(X, 2, 1)
       + cp.mixed_norm(X - C, 1, np.inf))
cons = [cp.trace(X) == 1]
record("mnorm", cp.Problem(cp.Minimize(obj), cons), [X], cons)

with open(OUT, "w") as f:
    f.write("\n".join(lines) + "\n")
print(f"wrote {len(lines)} lines to {OUT}")
