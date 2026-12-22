"""Reference values for test/test_atoms_exp_psd.f90: the exponential-cone and PSD atoms
(cvf_atoms_exp, cvf_atoms_psd) with cvxpy 1.9.4 and CLARABEL.

Entries of test/reference_atoms_exp_psd.txt:
    val_<name>    numeric value of an atom on fixed data (column-major)
    dcp_<name>    curvature code (0 constant, 1 affine, 2 convex, 3 concave, 4 unknown) and
                  sign code (0 unknown, 1 nonneg, 2 nonpos, 3 zero)
    <p>_in_*      input data of problem <p>
    <p>_dims, <p>_A, <p>_b, <p>_q, <p>_P, <p>_offset, <p>_cones, <p>_status, <p>_value,
    <p>_x<k>, <p>_d<k>: as in tools/ref_core.py (A and P are omitted for large problems)
    <p>_tstatus, <p>_tvalue, <p>_tx<k>, <p>_td<k>: the solution with tolerances 1e-10
Run with c:/fortran/fskfolio/.venv/Scripts/python tools/ref_atoms_exp_psd.py
"""
import os

import cvxpy as cp
import numpy as np

OUT = os.path.join(os.path.dirname(__file__), "..", "test", "reference_atoms_exp_psd.txt")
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


def record(name, prob, variables, constraints, write_a=True):
    data, chain, inv = prob.get_problem_data(solver=cp.CLARABEL)
    A = data["A"]
    n = A.shape[1]
    put(name + "_dims", [n, A.shape[0]])
    if write_a:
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
    prob.solve(solver=cp.CLARABEL)
    put(name + "_status", STATUS[prob.status])
    put(name + "_value", prob.value)
    if prob.status in ("optimal", "optimal_inaccurate"):
        for k, v in enumerate(variables):
            put(f"{name}_x{k + 1}", np.asarray(v.value))
        for k, c in enumerate(constraints):
            put(f"{name}_d{k + 1}", dual_layout(c))
    # the same problem solved to tight tolerances (TIGHT): the solutions at the default
    # tolerances of problems with exponential cones may differ by more than 1e-6 between
    # Clarabel versions, while both are near the tight solution
    prob.solve(solver=cp.CLARABEL, **TIGHT)
    put(name + "_tstatus", STATUS[prob.status])
    put(name + "_tvalue", prob.value)
    for k, v in enumerate(variables):
        put(f"{name}_tx{k + 1}", np.asarray(v.value))
    for k, c in enumerate(constraints):
        put(f"{name}_td{k + 1}", dual_layout(c))


CURV = {"CONSTANT": 0, "AFFINE": 1, "CONVEX": 2, "CONCAVE": 3, "UNKNOWN": 4}


def dcp(name, e):
    s = 3 if e.is_zero() else (1 if e.is_nonneg() else (2 if e.is_nonpos() else 0))
    put("dcp_" + name, [CURV[e.curvature], s])


rng = np.random.default_rng(2024)

# ---------------------------------------------------------------- numeric values
xv = np.array([0.5, 1.5, 2.0])
yv = np.array([1.0, 0.5, 3.0])
zv = np.array([-1.5, 0.3, 2.2])
Mv = np.array([[0.2, -0.4, 1.0], [1.5, 0.7, -0.3]])
put("in_xv", xv)
put("in_yv", yv)
put("in_zv", zv)
put_mat("in_Mv", Mv)
put("val_exp", cp.exp(zv).value)
put("val_log", cp.log(xv).value)
put("val_entr", cp.entr(xv).value)
put("val_entr0", cp.entr(np.array([0.0, 1.0])).value)
put("val_kl_div", cp.kl_div(xv, yv).value)
put("val_rel_entr", cp.rel_entr(xv, yv).value)
put("val_rel_entr_s", cp.rel_entr(xv, 2.0).value)
put("val_lse", cp.log_sum_exp(zv).value)
put("val_lse_m", cp.log_sum_exp(Mv).value)
put("val_lse_0", cp.log_sum_exp(Mv, axis=0).value)
put("val_lse_1", cp.log_sum_exp(Mv, axis=1).value)
put("val_logistic", cp.logistic(zv).value)
put("val_log1p", cp.log1p(zv).value)
put("val_xexp", cp.xexp(zv).value)
put("val_loggamma", cp.loggamma(np.array([0.3, 1.0, 2.5, 6.0])).value)
put("val_log_normcdf", cp.log_normcdf(np.array([-3.0, -1.2, 0.0, 0.7, 2.5])).value)
put("val_normcdf", cp.nlp.normcdf(zv).value)

S = np.array([[2.0, 0.5, -0.3], [0.5, 1.5, 0.2], [-0.3, 0.2, 1.0]])
B = rng.normal(size=(3, 4))
put_mat("in_S", S)
put_mat("in_B", B)
put("val_lambda_max", cp.lambda_max(S).value)
put("val_lambda_min", cp.lambda_min(S).value)
put("val_lsl2", cp.lambda_sum_largest(S, 2).value)
put("val_lsl15", cp.lambda_sum_largest(S, 1.5).value)
put("val_lss2", cp.lambda_sum_smallest(S, 2).value)
put("val_sigma_max", cp.sigma_max(B).value)
put("val_norm_nuc", cp.normNuc(B).value)
put("val_log_det", cp.log_det(S).value)
put("val_matrix_frac", cp.matrix_frac(B, cp.Constant(S)).value)
put("val_tr_inv", cp.tr_inv(S).value)
put("val_vne", cp.von_neumann_entr(S / np.trace(S)).value)
S2 = np.array([[1.0, 0.3], [0.3, 0.5]])
Y2 = np.array([[0.7, -0.1], [-0.1, 0.9]])
put_mat("in_S2", S2)
put_mat("in_Y2", Y2)
put("val_qre", cp.quantum_rel_entr(S2, Y2).value)
R4 = np.array([[0.4, 0.1, 0.0, 0.05], [0.1, 0.3, 0.02, 0.0], [0.0, 0.02, 0.2, 0.01],
               [0.05, 0.0, 0.01, 0.1]])
put_mat("in_R4", R4)
put("val_qce", cp.quantum_cond_entr(R4, (2, 2)).value)
put("val_ptrace0", cp.partial_trace(cp.Constant(R4), (2, 2), 0).value)
put("val_ptrace1", cp.partial_trace(cp.Constant(R4), (2, 2), 1).value)

# ---------------------------------------------------------------- DCP analysis
x = cp.Variable(3)
xn = cp.Variable(3, nonneg=True)
y = cp.Variable(3)
X = cp.Variable((3, 3), symmetric=True)
dcp("exp", cp.exp(x))
dcp("log", cp.log(x))
dcp("log_exp", cp.log(cp.exp(x)))
dcp("exp_log", cp.exp(cp.log(x)))
dcp("entr", cp.entr(x))
dcp("kl_div", cp.kl_div(x, y))
dcp("rel_entr", cp.rel_entr(x, y))
dcp("rel_entr_log", cp.rel_entr(x, cp.log(y)))
dcp("lse", cp.log_sum_exp(x))
dcp("lse_nn", cp.log_sum_exp(xn))
dcp("logistic", cp.logistic(x))
dcp("log1p_nn", cp.log1p(xn))
dcp("xexp", cp.xexp(x))
dcp("xexp_nn", cp.xexp(xn))
dcp("loggamma", cp.loggamma(x))
dcp("loggamma_exp", cp.loggamma(cp.exp(x)))
dcp("log_normcdf", cp.log_normcdf(x))
dcp("log_normcdf_log", cp.log_normcdf(cp.log(x)))
dcp("normcdf", cp.nlp.normcdf(x))
dcp("neg_entr_sum", -cp.sum(cp.entr(x)))
dcp("lambda_max", cp.lambda_max(X))
dcp("lambda_min", cp.lambda_min(X))
dcp("lsl", cp.lambda_sum_largest(X, 2))
dcp("lss", cp.lambda_sum_smallest(X, 2))
dcp("sigma_max", cp.sigma_max(X))
dcp("norm_nuc", cp.normNuc(X))
dcp("log_det", cp.log_det(X))
dcp("log_det_neg", -cp.log_det(X))
dcp("matrix_frac", cp.matrix_frac(x, X))
dcp("tr_inv", cp.tr_inv(X))
dcp("vne", cp.von_neumann_entr(X))
dcp("lmax_lmax", cp.lambda_max(cp.lambda_max(X) * np.eye(2)))

# ---------------------------------------------------------------- problems
# 1. exp: minimize sum(exp(x)) - c'x, sum(x) <= 1
c = np.array([1.0, 2.0, 0.5])
put("expp_in_c", c)
x = cp.Variable(3)
cons = [cp.sum(x) <= 1]
record("expp", cp.Problem(cp.Minimize(cp.sum(cp.exp(x)) - c @ x), cons), [x], cons)

# 2. entropy maximization with linear equality constraints
A = np.array([[1.0, 2.0, 0.0, 1.0, 3.0], [0.0, 1.0, 1.0, 2.0, 0.5]])
b = np.array([1.4, 0.9])
put_mat("entmax_in_A", A)
put("entmax_in_b", b)
x = cp.Variable(5)
cons = [A @ x == b, cp.sum(x) == 1]
record("entmax", cp.Problem(cp.Maximize(cp.sum(cp.entr(x))), cons), [x], cons)

# 3. logistic regression with l2 regularization (quadratic objective)
m, n = 10, 2
Xd = rng.normal(size=(m, n))
w0 = np.array([1.0, -1.5])
yd = np.where(Xd @ w0 + 0.3 * rng.normal(size=m) > 0, 1.0, -1.0)
put_mat("logreg_in_X", Xd)
put("logreg_in_y", yd)
w = cp.Variable(n)
b0 = cp.Variable()
obj = cp.sum(cp.logistic(-cp.multiply(yd, Xd @ w + b0))) + 0.1 * cp.sum_squares(w)
record("logreg", cp.Problem(cp.Minimize(obj)), [w, b0], [])

# 4. log_sum_exp of an affine expression; along the axes of a matrix
A = rng.normal(size=(4, 2))
b = rng.normal(size=4)
put_mat("lse_in_A", A)
put("lse_in_b", b)
x = cp.Variable(2)
cons = [cp.sum(x) == 1, x >= -2]
record("lse", cp.Problem(cp.Minimize(cp.log_sum_exp(A @ x + b)), cons), [x], cons)
C = rng.normal(size=(3, 2))
put_mat("lseax_in_C", C)
Xv = cp.Variable((3, 2))
cons = [cp.sum(Xv) == 1, Xv >= -3]
obj = cp.sum(cp.log_sum_exp(Xv - C, axis=0)) + cp.sum(cp.log_sum_exp(Xv, axis=1))
record("lseax", cp.Problem(cp.Minimize(obj), cons), [Xv], cons)

# 5. KL-divergence projection onto an affine set; relative entropy
q = np.array([0.1, 0.2, 0.3, 0.4])
Aq = np.array([[1.0, 2.0, 3.0, 4.0]])
put("kl_in_q", q)
x = cp.Variable(4)
cons = [cp.sum(x) == 1, Aq @ x == 2.2]
record("kl", cp.Problem(cp.Minimize(cp.sum(cp.kl_div(x, q))), cons), [x], cons)
x = cp.Variable(4)
yv2 = cp.Variable(4)
cons = [cp.sum(x) == 1, x[0] >= 0.4, yv2 == q]
record("relent", cp.Problem(cp.Minimize(cp.sum(cp.rel_entr(x, yv2))), cons), [x, yv2], cons)

# 6. water-filling with log; log1p
alpha = np.array([0.8, 1.0, 1.3])
put("wf_in_alpha", alpha)
x = cp.Variable(3)
cons = [cp.sum(x) == 1, x >= 0]
record("wf", cp.Problem(cp.Maximize(cp.sum(cp.log(alpha + x))), cons), [x], cons)
c = np.array([0.5, 0.25, 1.0])
put("l1p_in_c", c)
x = cp.Variable(3)
cons = [x <= 2]
record("l1p", cp.Problem(cp.Maximize(cp.sum(cp.log1p(x)) - c @ x), cons), [x], cons)

# 7. xexp
c = np.array([2.0, 3.0, 0.5])
put("xexp_in_c", c)
x = cp.Variable(3, nonneg=True)
record("xexp", cp.Problem(cp.Minimize(cp.sum(cp.xexp(x)) - c @ x)), [x], [])

# 8. loggamma
x = cp.Variable(2)
cons = [cp.sum(x) == 5]
record("lgam", cp.Problem(cp.Minimize(cp.sum(cp.loggamma(x))), cons), [x], cons)

# 9. log_normcdf: in the objective (quadratic path) and in a constraint (conic path)
x = cp.Variable(2)
cons = [cp.sum(x) <= 1]
record("lncdf", cp.Problem(cp.Maximize(cp.sum(cp.log_normcdf(x))), cons), [x], cons)
x = cp.Variable(2)
cons = [cp.log_normcdf(x) >= -0.5]
record("lncdf2", cp.Problem(cp.Minimize(cp.sum(x)), cons), [x], cons)

# 10. eigenvalue SDPs
A0 = np.array([[2.0, 0.3, 0.1], [0.3, 1.0, -0.2], [0.1, -0.2, 1.5]])
A1 = np.array([[1.0, 0.0, 0.5], [0.0, -1.0, 0.0], [0.5, 0.0, 0.0]])
A2 = np.array([[0.0, 1.0, 0.0], [1.0, 0.0, 0.3], [0.0, 0.3, 1.0]])
put_mat("eig_in_A0", A0)
put_mat("eig_in_A1", A1)
put_mat("eig_in_A2", A2)
x = cp.Variable(2)
cons = [x >= -1, x <= 1]
record("lmax", cp.Problem(cp.Minimize(cp.lambda_max(A0 + x[0] * A1 + x[1] * A2)), cons),
       [x], cons)
x = cp.Variable(2)
cons = [cp.sum(x) == 0.5]
record("lmin", cp.Problem(cp.Maximize(cp.lambda_min(A0 + x[0] * A1 + x[1] * A2)), cons),
       [x], cons)
M = cp.Variable((2, 2))
cons = [M[0, 0] == 1, M[1, 1] == 2, M[0, 1] >= 0.5]
record("lmaxns", cp.Problem(cp.Minimize(cp.lambda_max(M)), cons), [M], cons)
X = cp.Variable((3, 3), symmetric=True)
cons = [cp.diag(X) == np.array([1.0, 2.0, 3.0]), X[0, 1] == 0.5]
record("lsl", cp.Problem(cp.Minimize(cp.lambda_sum_largest(X, 2)), cons), [X], cons)
X = cp.Variable((3, 3), symmetric=True)
cons = [cp.trace(X) == 3, X[0, 1] == 0.5, X[1, 2] == -0.3, X >> 0]
record("lss", cp.Problem(cp.Maximize(cp.lambda_sum_smallest(X, 1.5)), cons), [X], cons)

# 11. sigma_max of an affine matrix function
C0 = rng.normal(size=(2, 3))
C1 = rng.normal(size=(2, 3))
C2 = rng.normal(size=(2, 3))
put_mat("smax_in_C0", C0)
put_mat("smax_in_C1", C1)
put_mat("smax_in_C2", C2)
x = cp.Variable(2)
record("smax", cp.Problem(cp.Minimize(cp.sigma_max(C0 + x[0] * C1 + x[1] * C2))), [x], [])

# 12. nuclear-norm matrix completion
Mk = np.array([[1.0, 2.0, 0.0], [2.0, 0.0, 6.0], [0.0, 6.0, 9.0]])
mask = np.array([[1.0, 1.0, 0.0], [1.0, 0.0, 1.0], [0.0, 1.0, 1.0]])
put_mat("nuc_in_M", Mk)
put_mat("nuc_in_mask", mask)
X = cp.Variable((3, 3))
cons = [cp.multiply(mask, X) == mask * Mk]
record("nuc", cp.Problem(cp.Minimize(cp.normNuc(X)), cons), [X], cons)

# 13. maximum-likelihood covariance (inverse) estimation with a sparsity constraint
Z = rng.normal(size=(20, 3))
Sc = np.cov(Z.T)
put_mat("mle_in_S", Sc)
X = cp.Variable((3, 3), symmetric=True)
cons = [X[0, 2] == 0]
record("mle", cp.Problem(cp.Maximize(cp.log_det(X) - cp.trace(Sc @ X)), cons), [X], cons)

# 14. matrix_frac: variable P (PSD canonicalization), constant P (quadratic form)
v = np.array([1.0, 2.0])
put("mfrac_in_v", v)
P = cp.Variable((2, 2), symmetric=True)
cons = [cp.trace(P) == 1, P >> 0.1 * np.eye(2)]
record("mfrac", cp.Problem(cp.Minimize(cp.matrix_frac(v, P)), cons), [P], cons)
Pc = np.array([[2.0, 0.5], [0.5, 1.0]])
put_mat("mfrac2_in_P", Pc)
x = cp.Variable(2)
cons = [cp.sum(x) == 1]
record("mfrac2", cp.Problem(cp.Minimize(cp.matrix_frac(x, cp.Constant(Pc))), cons), [x], cons)
x = cp.Variable(2)
cons = [cp.sum(x) == 1]
record("mfrac3", cp.Problem(cp.Minimize(cp.matrix_frac(x, Pc)), cons), [x], cons)

# 15. tr_inv
Ct = np.array([[2.0, 0.3, 0.0], [0.3, 1.0, 0.1], [0.0, 0.1, 1.5]])
put_mat("trinv_in_C", Ct)
X = cp.Variable((3, 3), symmetric=True)
record("trinv", cp.Problem(cp.Minimize(cp.tr_inv(X) + cp.trace(Ct @ X))), [X], [])

# 16. von Neumann entropy (exact and quadrature approximation)
X = cp.Variable((3, 3), symmetric=True)
cons = [cp.trace(X) == 1, X[0, 1] == 0.2, X[1, 2] == -0.1]
record("vne", cp.Problem(cp.Maximize(cp.von_neumann_entr(X)), cons), [X], cons)
X = cp.Variable((2, 2), symmetric=True)
cons = [cp.trace(X) == 1, X[0, 1] == 0.2]
record("vneq", cp.Problem(cp.Maximize(cp.von_neumann_entr(X, (2, 2))), cons), [X], cons)

# 17. quantum relative entropy and conditional entropy
X = cp.Variable((2, 2), symmetric=True)
cons = [cp.trace(X) == 1, X[0, 1] == 0.1]
record("qre", cp.Problem(cp.Minimize(cp.quantum_rel_entr(X, Y2)), cons), [X], cons)
rho = cp.Variable((4, 4), symmetric=True)
cons = [cp.trace(rho) == 1, rho[0, 3] == 0.2, rho[1, 2] == 0.1, rho >> 0]
record("qce", cp.Problem(cp.Maximize(cp.quantum_cond_entr(rho, (2, 2), 0, (2, 2))), cons),
       [rho], cons, write_a=False)

with open(OUT, "w") as f:
    f.write("\n".join(lines) + "\n")
print("wrote", OUT, len(lines), "entries")
