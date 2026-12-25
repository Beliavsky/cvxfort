"""Reference values for test/test_dgp.f90 and test/test_dqcp.f90 (cvxpy 1.9.4).

DGP part: log-log curvature classifications (cvxpy's log_log_curvature and is_dgp), and the
solutions of geometric programs solved with solve(gp=True) (CLARABEL): box volume
maximization, the DGP tutorial problem, a vector posynomial design problem, Perron-Frobenius
eigenvalue matrix completion, one_minus_pos / diff_pos, eye_minus_inv, gmatmul / cumprod,
variable bounds, a parametrized (DPP) problem and an infeasible problem.
DQCP part: quasiconvexity classifications (is_quasiconvex, is_quasiconcave, is_dqcp) and the
solutions of quasiconvex programs solved with solve(qcp=True): the DQCP tutorial ratio
problem, length minimization, dist_ratio, ceil, condition number minimization,
gen_lambda_max, products and ratios, sign, explicit bisection bounds and an infeasible
problem.

File format: "name n v1 ... vn" per line (matrices row by row, numpy order).
Run with c:/fortran/fskfolio/.venv/Scripts/python tools/ref_dgp_dqcp.py
"""
import os
import warnings

import cvxpy as cp
import numpy as np

warnings.filterwarnings("ignore")

OUT = os.path.join(os.path.dirname(__file__), "..", "test", "reference_dgp_dqcp.txt")
lines = []


def put(name, v):
    v = np.atleast_1d(np.asarray(v, dtype=float)).ravel()
    lines.append(f"{name} {v.size} " + " ".join(repr(float(x)) for x in v))


def put_mat(name, m):
    put(name, np.asarray(m, dtype=float).ravel(order="C"))


LLC = {"LOG-LOG CONSTANT": 0, "LOG-LOG AFFINE": 1, "LOG-LOG CONVEX": 2,
       "LOG-LOG CONCAVE": 3, "UNKNOWN": 4}

# ============================ DGP classification ============================
x = cp.Variable(pos=True)
y = cp.Variable(pos=True)
z = cp.Variable(pos=True)
v = cp.Variable(3, pos=True)
X = cp.Variable((2, 2), pos=True)
A = np.array([[1.0, 2.0, 0.5], [0.3, 1.0, 2.0]])
G = np.array([[1.0, -0.5, 2.0], [0.5, 0.0, -1.0]])
P = np.array([[2.0, 0.5, 1.0], [0.5, 1.0, 0.3], [1.0, 0.3, 3.0]])
# order must match test_dgp.f90
exprs = [
    x,                                        # 1
    cp.Constant(2.0),                         # 2
    x * y,                                    # 3
    x + y,                                    # 4
    3.0 * x**0.5 * y**-1.5,                   # 5
    x / y,                                    # 6
    cp.maximum(x, y),                         # 7
    cp.minimum(x, y),                         # 8
    cp.exp(x),                                # 9
    cp.log(x),                                # 10
    cp.one_minus_pos(x),                      # 11
    x - y,                                    # 12
    cp.prod(v),                               # 13
    cp.sum(v),                                # 14
    A @ v,                                    # 15
    cp.geo_mean(v),                           # 16
    cp.pf_eigenvalue(X),                      # 17
    cp.eye_minus_inv(X),                      # 18
    cp.gmatmul(G, v),                         # 19
    cp.cumprod(v),                            # 20
    cp.trace(X),                              # 21
    cp.pnorm(v, 2),                           # 22
    cp.norm1(v),                              # 23
    cp.norm_inf(v),                           # 24
    cp.inv_pos(x + y),                        # 25
    cp.sqrt(x + y),                           # 26
    x * y + cp.one_minus_pos(z),              # 27
    -x,                                       # 28
    cp.Constant(-2.0),                        # 29
    cp.quad_over_lin(v, x),                   # 30
    cp.diff_pos(x, y),                        # 31
    cp.max(v),                                # 32
    cp.quad_form(v, P),                       # 33
    cp.xexp(x),                               # 34
    cp.prod(X, axis=0),                       # 35
    cp.sum(X, axis=1),                        # 36
    x * cp.minimum(y, z),                     # 37
    cp.maximum(x * y, z) / x,                 # 38
    cp.one_minus_pos(x * y) * z,              # 39
    cp.power(cp.one_minus_pos(x), -2.0),      # 40
]
put("dgp_curv", [LLC[e.log_log_curvature] for e in exprs])
put("dgp_isdgp", [e.is_dgp() for e in exprs])

# problems: is_dgp
p_ = cp.Parameter(pos=True)
p_.value = 2.0
probs = [
    cp.Problem(cp.Minimize(x + y), [x * y >= 1.0]),
    cp.Problem(cp.Maximize(x * y), [x + y <= 1.0]),
    cp.Problem(cp.Minimize(x * y), [x + y <= 1.0]),       # x + y <= 1 ok, objective ok
    cp.Problem(cp.Minimize(x - y), []),
    cp.Problem(cp.Minimize(x + y), [x + y == 1.0]),         # posynomial equality: not DGP
    cp.Problem(cp.Minimize(p_ * x + y), [x * y >= p_]),
]
put("dgp_prob_isdgp", [pr.is_dgp() for pr in probs])
put("dgp_prob_isdpp", [pr.is_dgp(dpp=True) for pr in probs])

# ============================ DGP problems ============================
# box volume maximization (DGP tutorial)
h = cp.Variable(pos=True)
w = cp.Variable(pos=True)
d = cp.Variable(pos=True)
A_wall, A_flr, alpha, beta, gamma, delta = 100.0, 10.0, 0.5, 2.0, 0.5, 2.0
prob = cp.Problem(cp.Maximize(h * w * d), [
    A_wall >= 2 * (h * w + h * d), A_flr >= w * d, alpha <= h / w, h / w <= beta,
    gamma <= d / w, d / w <= delta])
prob.solve(gp=True, solver=cp.CLARABEL)
put("box_value", prob.value)
put("box_x", [h.value, w.value, d.value])

# DGP tutorial
prob = cp.Problem(cp.Maximize(x * y * z), [
    4 * x * y * z + 2 * x * z <= 10, x <= 2 * y, y <= 2 * x, z >= 1])
prob.solve(gp=True, solver=cp.CLARABEL)
put("tut_value", prob.value)
put("tut_x", [x.value, y.value, z.value])
put("tut_duals", [c.dual_value for c in prob.constraints])

# vector posynomial design
prob = cp.Problem(cp.Minimize(cp.sum(cp.inv_pos(v)) + cp.max(v)), [
    A @ v <= np.array([4.0, 5.0]), 1.0 <= cp.prod(v), cp.geo_mean(v) <= 1.5])
prob.solve(gp=True, solver=cp.CLARABEL)
put("posy_value", prob.value)
put("posy_x", v.value)

# Perron-Frobenius eigenvalue matrix completion (cvxpy test_dgp)
X3 = cp.Variable((3, 3), pos=True)
prob = cp.Problem(cp.Minimize(cp.pf_eigenvalue(X3)), [
    X3[0, 0] == 1.0, X3[0, 2] == 1.9, X3[1, 1] == 0.8, X3[2, 0] == 3.2, X3[2, 1] == 5.9,
    X3[0, 1] * X3[1, 0] * X3[1, 2] * X3[2, 2] == 1.0])
prob.solve(gp=True, solver=cp.CLARABEL)
put("pf_value", prob.value)
put_mat("pf_x", X3.value)

# one_minus_pos and diff_pos
prob = cp.Problem(cp.Maximize(x * y), [y <= cp.one_minus_pos(x)])
prob.solve(gp=True, solver=cp.CLARABEL)
put("omp_value", prob.value)
put("omp_x", [x.value, y.value])
prob = cp.Problem(cp.Maximize(x * y * y), [x <= cp.diff_pos(cp.Constant(3.0), y)])
prob.solve(gp=True, solver=cp.CLARABEL)
put("dpos_value", prob.value)
put("dpos_x", [x.value, y.value])

# eye_minus_inv (cvxpy test_dgp)
X2 = cp.Variable((2, 2), pos=True)
prob = cp.Problem(cp.Minimize(cp.trace(cp.eye_minus_inv(X2))), [
    cp.geo_mean(cp.diag(X2)) == 0.1, cp.geo_mean(cp.hstack([X2[0, 1], X2[1, 0]])) == 0.1])
prob.solve(gp=True, solver=cp.CLARABEL)
put("emi_value", prob.value)
put_mat("emi_x", X2.value)

# gmatmul and cumprod
prob = cp.Problem(cp.Minimize(cp.sum(cp.gmatmul(G, v)) + cp.sum(cp.inv_pos(v))), [
    cp.cumprod(v) <= np.array([2.0, 3.0, 4.0]), v >= 0.5])
prob.solve(gp=True, solver=cp.CLARABEL)
put("gm_value", prob.value)
put("gm_x", v.value)

# bounds
xb = cp.Variable(pos=True, bounds=[2.0, 5.0])
prob = cp.Problem(cp.Minimize(xb + 1 / xb))
prob.solve(gp=True, solver=cp.CLARABEL)
put("bnd_value", prob.value)
put("bnd_x", xb.value)

# parametrized: minimize p x + y s.t. x y >= p (value 2 p for p x y = p^2 ...)
a = cp.Parameter(pos=True)
prob = cp.Problem(cp.Minimize(a * x + y), [x * y >= a, x <= 3.0])
vals = []
for av in [1.0, 2.0, 4.0, 0.5]:
    a.value = av
    prob.solve(gp=True, solver=cp.CLARABEL)
    vals += [prob.value, x.value, y.value]
put("par_values", vals)

# infeasible
prob = cp.Problem(cp.Minimize(x), [x >= 2.0, x <= 1.0])
prob.solve(gp=True, solver=cp.CLARABEL)
prob2 = cp.Problem(cp.Maximize(x), [x >= 2.0, x <= 1.0])
prob2.solve(gp=True, solver=cp.CLARABEL)
put("inf_values", [prob.value, prob2.value])

# ============================ DQCP classification ============================
x = cp.Variable()
u = cp.Variable(nonneg=True)
u2 = cp.Variable(nonneg=True)
wn = cp.Variable(nonpos=True)
v = cp.Variable(3)
M = cp.Variable((2, 2))
B = cp.Variable((2, 2))
a3 = np.array([1.0, 0.0, 0.0])
b3 = np.array([0.0, 1.0, 0.0])
qexprs = [
    cp.ceil(x),                                # 1
    cp.floor(x),                               # 2
    cp.sign(x),                                # 3
    cp.length(v),                              # 4
    x / u,                                     # 5
    cp.multiply(u, wn),                        # 6
    cp.multiply(u, u2),                        # 7
    cp.dist_ratio(v, a3, b3),                  # 8
    cp.condition_number(M),                    # 9
    cp.gen_lambda_max(M, B),                   # 10
    -cp.ceil(x),                               # 11
    cp.maximum(cp.ceil(x), cp.length(v)),      # 12
    cp.minimum(cp.multiply(u, u2), cp.sqrt(u)),  # 13
    cp.exp(cp.length(v)),                      # 14
    cp.ceil(x) + cp.floor(x),                  # 15
    cp.sqrt(u) / u2,                           # 16
    cp.abs(x) / u,                             # 17
    cp.multiply(x, u),                         # 18
    2 * cp.ceil(x) + 1,                        # 19
    cp.sign(v),                                # 20
    cp.square(x),                              # 21
    cp.ceil(cp.abs(x)),                        # 22
    cp.max(cp.hstack([cp.ceil(x), cp.length(v)])),  # 23
    cp.length(v) * 2.0,                        # 24
    -cp.sqrt(x) / u,                           # 25
]
put("dqcp_qcvx", [e.is_quasiconvex() for e in qexprs])
put("dqcp_qccv", [e.is_quasiconcave() for e in qexprs])
put("dqcp_isdqcp", [e.is_dqcp() for e in qexprs])

# ============================ DQCP problems ============================
# DQCP tutorial: minimize -sqrt(x)/y s.t. exp(x) <= y
xs = cp.Variable()
ys = cp.Variable(pos=True)
prob = cp.Problem(cp.Minimize(-cp.sqrt(xs) / ys), [cp.exp(xs) <= ys])
put("q_isdqcp", [prob.is_dqcp(), prob.is_dcp()])
prob.solve(qcp=True, solver=cp.CLARABEL)
put("tutq_value", prob.value)
put("tutq_x", [xs.value, ys.value])

# length minimization
rng = np.random.default_rng(7)
n, m = 10, 15
Al = rng.standard_normal((m, n))
bl = rng.standard_normal(m)
put_mat("len_A", Al)
put("len_b", bl)
xl = cp.Variable(n)
deltas = [0.9, 0.6, 0.3]
res = []
for dl in deltas:
    rmin = np.linalg.lstsq(Al, bl, rcond=None)[0]
    r0 = np.linalg.norm(Al @ rmin - bl)
    prob = cp.Problem(cp.Minimize(cp.length(xl)),
                      [cp.norm(Al @ xl - bl) <= r0 + dl * (np.linalg.norm(bl) - r0)])
    prob.solve(qcp=True, solver=cp.CLARABEL)
    res += [prob.value, r0 + dl * (np.linalg.norm(bl) - r0)]
put("len_values", res)

# dist_ratio
x2 = cp.Variable(2)
prob = cp.Problem(cp.Minimize(cp.dist_ratio(x2, np.array([0.0, 0.0]), np.array([3.0, 0.0]))),
                  [x2 >= 1.0, x2[0] <= 1.4])
prob.solve(qcp=True, solver=cp.CLARABEL)
put("dr_value", prob.value)
put("dr_x", x2.value)

# ceil
prob = cp.Problem(cp.Minimize(cp.ceil(cp.norm(x2 - np.array([0.5, 0.0])))), [cp.sum(x2) == 5.0])
prob.solve(qcp=True, solver=cp.CLARABEL)
put("ceil_value", prob.value)

# condition number (cvxpy test_dqcp)
Am = cp.Variable((2, 2), PSD=True)
prob = cp.Problem(cp.Minimize(cp.condition_number(Am)), [
    Am[0, 0] == 2.0, Am[1, 1] == 3.0, Am[0, 1] <= 2, Am[0, 1] >= 1, Am[1, 0] <= 2,
    Am[1, 0] >= 1])
prob.solve(qcp=True, solver=cp.CLARABEL)
put("cond_value", prob.value)
put_mat("cond_x", Am.value)

# gen_lambda_max
A0 = np.array([[2.0, 1.0], [1.0, 3.0]])
A1 = np.array([[1.0, 0.0], [0.0, -1.0]])
B0 = np.array([[2.0, 0.5], [0.5, 1.0]])
xg = cp.Variable()
prob = cp.Problem(cp.Minimize(cp.gen_lambda_max(A0 + xg * A1, B0)), [xg >= -1, xg <= 1])
prob.solve(qcp=True, solver=cp.CLARABEL)
# cvxpy counts a bisection step stopped by Clarabel's iteration limit (user_limit, with a
# meaningless point) as feasible and stops early here (2.2598 at x = 0.75, a bisection
# interval [1.999945, 1.9999456]) instead of the exact minimum, lambda_max = 2 at x = 1.
# cvxfort reproduces this; the point of the user_limit step is not reproducible digit for
# digit (the iterates of the 200 iterations diverge)
put("glm_cvxpy_value", prob.value)
put("glm_cvxpy_x", xg.value)
grid = np.linspace(-1.0, 1.0, 2001)
lam = [np.max(np.linalg.eigvals(np.linalg.solve(B0, A0 + t * A1)).real) for t in grid]
put("glm_value", min(lam))
put("glm_x", grid[int(np.argmin(lam))])

# maximize a product
u = cp.Variable(nonneg=True)
u2 = cp.Variable(nonneg=True)
prob = cp.Problem(cp.Maximize(cp.multiply(u, u2)), [u + 2 * u2 <= 4])
prob.solve(qcp=True, solver=cp.CLARABEL)
put("prod_value", prob.value)
put("prod_x", [u.value, u2.value])

# ratio (square(x) + 1) / (x + 1)
xr = cp.Variable(nonneg=True)
prob = cp.Problem(cp.Minimize((cp.square(xr) + 1) / (xr + 1)), [xr <= 3])
prob.solve(qcp=True, solver=cp.CLARABEL)
put("ratio_value", prob.value)
put("ratio_x", xr.value)
prob.solve(qcp=True, solver=cp.CLARABEL, low=0.0, high=2.0, eps=1e-8)
put("ratio_lh_value", prob.value)
put("ratio_lh_x", xr.value)

# nonneg times nonpos
wn = cp.Variable(nonpos=True)
prob = cp.Problem(cp.Minimize(cp.multiply(u, wn)), [u <= 2, wn >= -3])
prob.solve(qcp=True, solver=cp.CLARABEL)
put("mul_value", prob.value)
put("mul_x", [u.value, wn.value])

# sign
xs = cp.Variable()
prob = cp.Problem(cp.Minimize(cp.sign(xs)), [xs >= -3, xs <= 2])
prob.solve(qcp=True, solver=cp.CLARABEL)
put("sign_value", prob.value)

# maximize a ratio: concave nonnegative over affine positive
xq = cp.Variable(nonneg=True)
prob = cp.Problem(cp.Maximize(cp.sqrt(xq) / (xq + 1)), [xq <= 4])
prob.solve(qcp=True, solver=cp.CLARABEL)
put("mratio_value", prob.value)
put("mratio_x", xq.value)

# infeasible
prob = cp.Problem(cp.Minimize(cp.ceil(xs)), [xs >= 2, xs <= 1])
prob.solve(qcp=True, solver=cp.CLARABEL)
prob2 = cp.Problem(cp.Maximize(cp.ceil(xs)), [xs >= 2, xs <= 1])
prob2.solve(qcp=True, solver=cp.CLARABEL)
put("qinf_values", [prob.value, prob2.value])

with open(OUT, "w") as f:
    f.write("\n".join(lines) + "\n")
print(f"wrote {len(lines)} lines to {OUT}")
