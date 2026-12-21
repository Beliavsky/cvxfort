"""Reference values for test/test_dpp.f90 and test/test_mip.f90 (cvxpy 1.9.4).

DPP part: is_dpp / is_dcp classifications, solutions of parametrized problems re-solved for
sequences of parameter values (CLARABEL), and get_problem_data after parameter changes.
Mixed-integer part: optimal values and solutions computed with HIGHS for MILPs and by
enumeration of the integer values (each continuous subproblem solved with CLARABEL) for
mixed-integer QPs and SOCPs.

File format: "name n v1 ... vn" per line (matrices row by row, numpy order).
Run with c:/fortran/fskfolio/.venv/Scripts/python tools/ref_dpp_mip.py
"""
import itertools
import os

import cvxpy as cp
import numpy as np

OUT = os.path.join(os.path.dirname(__file__), "..", "test", "reference_dpp_mip.txt")
lines = []


def put(name, v):
    v = np.atleast_1d(np.asarray(v, dtype=float)).ravel()
    lines.append(f"{name} {v.size} " + " ".join(repr(float(x)) for x in v))


def put_mat(name, m):
    put(name, np.asarray(m, dtype=float).ravel(order="C"))


def put_data(name, prob):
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


# ============================ DPP classification ============================
x = cp.Variable(3)
y = cp.Variable()
p = cp.Parameter()
q = cp.Parameter()
pn = cp.Parameter(nonneg=True)
pv = cp.Parameter(3)
P = cp.Parameter((2, 3))
c3 = np.array([1.0, 2.0, 3.0])
# order must match test_dpp.f90 (expressions)
exprs = [
    p * x,                          # 1 parameter times variable
    (p * p) * x,                    # 2 product of parameters times variable
    p * q * x,                      # 3
    (p + q) * x,                    # 4 parameter-affine times variable
    pv @ x,                         # 5
    cp.multiply(pv, x) + pv,        # 6
    P @ x,                          # 7
    x / p,                          # 8 parameter in a denominator
    cp.sum_squares(p * x),          # 9
    pn * cp.sum_squares(x),         # 10 convex times nonneg parameter
    p * cp.sum_squares(x),          # 11 sign unknown: not DCP
    cp.quad_over_lin(x, pn),        # 12 DCP but not DPP
    cp.sum_squares(x - pv),         # 13
    2 * p * x,                      # 14
    p * c3 @ x,                     # 15 (p * c) @ x: parameter-affine data
]
put("cls_expr_dpp", [e.is_dpp() for e in exprs])
put("cls_expr_dcp", [e.is_dcp() for e in exprs])
# problems
probs = [
    cp.Problem(cp.Minimize(cp.sum_squares(x - pv) + pn * cp.sum(x)), [x >= -1]),
    cp.Problem(cp.Minimize(cp.quad_over_lin(x, pn)), [cp.sum(x) == 1]),
    cp.Problem(cp.Minimize(cp.sum(x)), [P @ x <= np.ones(2), x >= p]),
    cp.Problem(cp.Minimize(cp.sum(x)), [(p * q) * x >= 1]),
    cp.Problem(cp.Maximize(pv @ x - pn * cp.sum_squares(x)), [cp.sum(x) == 1, x >= 0]),
    cp.Problem(cp.Minimize(y), [y >= p * p]),
]
put("cls_prob_dpp", [pr.is_dpp() for pr in probs])
put("cls_prob_dcp", [pr.is_dcp() for pr in probs])

# ============================ Lasso path (50 values) ============================
rng = np.random.default_rng(7)
m, n = 15, 8
A = rng.standard_normal((m, n))
b = rng.standard_normal(m)
put_mat("lasso_in_A", A)
put("lasso_in_b", b)
lam = cp.Parameter(nonneg=True)
xl = cp.Variable(n)
tl = cp.Variable(n)
lasso = cp.Problem(cp.Minimize(cp.sum_squares(A @ xl - b) + lam * cp.sum(tl)),
                   [xl <= tl, -tl <= xl])
lams = np.logspace(-2, 1.5, 50)
put("lasso_lams", lams)
vals, xs = [], []
for v in lams:
    lam.value = v
    lasso.solve(solver=cp.CLARABEL)
    vals.append(lasso.value)
    xs.append(xl.value)
put("lasso_values", vals)
put_mat("lasso_x", np.array(xs))
lam.value = 0.7
put_data("lasso_data", lasso)

# ============================ portfolio (gamma path) ============================
na = 6
mu = rng.standard_normal(na) * 0.1 + 0.05
F = rng.standard_normal((na, na)) * 0.2
Sigma = F @ F.T + 0.01 * np.eye(na)
put("port_in_mu", mu)
put_mat("port_in_Sigma", Sigma)
gamma = cp.Parameter(nonneg=True)
mup = cp.Parameter(na)
w = cp.Variable(na)
port = cp.Problem(cp.Maximize(mup @ w - gamma * cp.quad_form(w, Sigma)),
                  [cp.sum(w) == 1, w >= 0])
gammas = np.logspace(-1, 2, 50)
put("port_gammas", gammas)
mup.value = mu
vals, ws, duals = [], [], []
for g in gammas:
    gamma.value = g
    port.solve(solver=cp.CLARABEL)
    vals.append(port.value)
    ws.append(w.value)
    duals.append(port.constraints[0].dual_value)
put("port_values", vals)
put_mat("port_w", np.array(ws))
put("port_dual", duals)
gamma.value = 3.0
mup.value = mu[::-1].copy()
put_data("port_data", port)
port.solve(solver=cp.CLARABEL)
put("port_mu2_value", port.value)
put("port_mu2_w", w.value)

# ============================ parametrized constraint matrix ============================
Ap = cp.Parameter((3, 4))
bp = cp.Parameter(3)
xa = cp.Variable(4)
cvec = np.array([-1.0, -2.0, 0.5, -1.5])
pa = cp.Problem(cp.Minimize(cvec @ xa), [Ap @ xa <= bp, xa >= 0, xa <= 2])
A1 = rng.uniform(0.2, 1.5, (3, 4))
b1 = rng.uniform(1.0, 3.0, 3)
A2 = rng.uniform(0.2, 1.5, (3, 4))
b2 = rng.uniform(1.0, 3.0, 3)
for k, (Av, bv) in enumerate([(A1, b1), (A2, b2)], start=1):
    put_mat(f"pa_in_A{k}", Av)
    put(f"pa_in_b{k}", bv)
    Ap.value = Av
    bp.value = bv
    put_data(f"pa_data{k}", pa)
    pa.solve(solver=cp.CLARABEL)
    put(f"pa_value{k}", pa.value)
    put(f"pa_x{k}", xa.value)
    put(f"pa_dual{k}", pa.constraints[0].dual_value)

# ============================ non-DPP problem ============================
pq = cp.Parameter(nonneg=True)
xq = cp.Variable(3)
nd = cp.Problem(cp.Minimize(cp.quad_over_lin(xq, pq) + cp.sum(xq)), [xq >= -3])
for k, v in enumerate([0.5, 2.0], start=1):
    pq.value = v
    nd.solve(solver=cp.CLARABEL)
    put(f"nd_value{k}", nd.value)
    put(f"nd_x{k}", xq.value)
    put_data(f"nd_data{k}", nd)

# ============================ parameter subtree canonicalized ============================
# a constant subtree with parameters (sum_squares(pv)) is canonicalized by cvxpy's DPP path
xs3 = cp.Variable(3)
ps = cp.Problem(cp.Minimize(cp.sum(xs3)), [xs3 >= -1, cp.sum_squares(pv) <= cp.sum(xs3) + 5])
pv.value = np.array([1.0, -2.0, 0.5])
put_data("ps_data", ps)
ps.solve(solver=cp.CLARABEL)
put("ps_value", ps.value)
put("ps_x", xs3.value)


# ============================ mixed-integer problems ============================
def enumerate_best(build, ranges):
    """minimize over integer vectors in the box: build(z) returns (problem, vars); the
    optimum must be unique (checked against the second best value)"""
    best = None
    values = []
    for z in itertools.product(*ranges):
        prob, vs = build(np.array(z, dtype=float))
        prob.solve(solver=cp.CLARABEL)
        if prob.status != "optimal":
            continue
        values.append(prob.value)
        if best is None or prob.value < best[0] - 1e-9:
            best = (prob.value, np.array(z, dtype=float), [v.value.copy() for v in vs])
    values.sort()
    assert values[1] - values[0] > 1e-4, "the integer optimum is not unique"
    return best


# knapsack (MILP, maximize)
nk = 12
val = rng.integers(5, 30, nk).astype(float)
wt = rng.integers(3, 20, nk).astype(float)
cap = float(np.floor(wt.sum() / 2.5))
put("knap_in_v", val)
put("knap_in_w", wt)
put("knap_in_cap", cap)
xk = cp.Variable(nk, boolean=True)
kp = cp.Problem(cp.Maximize(val @ xk), [wt @ xk <= cap])
kp.solve(solver=cp.HIGHS)
put("knap_value", kp.value)
put("knap_x", xk.value)
# uniqueness check by enumeration
cnt = sum(1 for z in itertools.product([0, 1], repeat=nk)
          if wt @ np.array(z) <= cap + 1e-9 and abs(val @ np.array(z) - kp.value) < 1e-6)
put("knap_unique", cnt == 1)

# assignment (MILP)
na2 = 5
C = rng.uniform(1.0, 10.0, (na2, na2))
put_mat("asg_in_C", C)
X = cp.Variable((na2, na2), boolean=True)
ap = cp.Problem(cp.Minimize(cp.sum(cp.multiply(C, X))),
                [cp.sum(X, axis=0) == 1, cp.sum(X, axis=1) == 1])
ap.solve(solver=cp.HIGHS)
put("asg_value", ap.value)
put("asg_X", X.value.ravel(order="F"))

# facility location (MILP): open y (boolean), assignment fractions Z (continuous)
nf, ncu = 4, 7
fixed = rng.uniform(5.0, 15.0, nf)
dist = rng.uniform(1.0, 10.0, (nf, ncu))
demand = rng.uniform(1.0, 3.0, ncu)
capf = rng.uniform(5.0, 9.0, nf)
put("fac_in_f", fixed)
put_mat("fac_in_D", dist)
put("fac_in_d", demand)
put("fac_in_cap", capf)
yf = cp.Variable(nf, boolean=True)
Z = cp.Variable((nf, ncu), nonneg=True)
fp = cp.Problem(cp.Minimize(fixed @ yf + cp.sum(cp.multiply(dist, Z))),
                [cp.sum(Z, axis=0) == 1, Z @ demand <= cp.multiply(capf, yf),
                 Z <= np.ones((nf, 1)) @ np.ones((1, ncu))])
fp.solve(solver=cp.HIGHS)
put("fac_value", fp.value)
put("fac_y", yf.value)

# general integer MILP with negative values, maximize
xi = cp.Variable(3, integer=True)
gi = cp.Problem(cp.Maximize(np.array([3.0, -2.0, 4.0]) @ xi),
                [np.array([[2.0, 1.0, 3.0], [-1.0, 2.0, 1.0]]) @ xi <= np.array([7.5, 4.2]),
                 xi >= -3, xi <= 4])
gi.solve(solver=cp.HIGHS)
put("gint_value", gi.value)
put("gint_x", xi.value)

# mixed-integer QP: integer x in [-3, 3]^3, continuous y
cq = np.array([0.7, -1.3, 2.2])
dq = np.array([1.1, -0.4])
sq = 1.9
put("miqp_in_c", cq)
put("miqp_in_d", dq)
put("miqp_in_s", sq)


def build_miqp(z):
    yv = cp.Variable(2)
    pr = cp.Problem(cp.Minimize(cp.sum_squares(z - cq) + cp.sum_squares(yv - dq)),
                    [cp.sum(yv) + np.sum(z) == sq, yv >= -2])
    return pr, [yv]


best = enumerate_best(build_miqp, [range(-3, 4)] * 3)
put("miqp_value", best[0])
put("miqp_x", best[1])
put("miqp_y", best[2][0])

# boolean least squares (tiny)
Ab = rng.standard_normal((8, 6))
bb = rng.standard_normal(8)
put_mat("bls_in_A", Ab)
put("bls_in_b", bb)
bestv, bestz = None, None
for z in itertools.product([0, 1], repeat=6):
    v = np.sum((Ab @ np.array(z) - bb) ** 2)
    if bestv is None or v < bestv:
        bestv, bestz = v, np.array(z, dtype=float)
put("bls_value", bestv)
put("bls_x", bestz)

# mixed-integer SOCP: integer x in a ball, continuous t
x0 = np.array([0.4, 1.6, -0.7])
cs = np.array([1.0, -2.0, 0.5])
put("misocp_in_x0", x0)
put("misocp_in_c", cs)


def build_misocp(z):
    tv = cp.Variable()
    pr = cp.Problem(cp.Minimize(cs @ z + tv), [cp.SOC(tv, cp.Constant(z - x0)), tv <= 2.2])
    return pr, [tv]


best = enumerate_best(build_misocp, [range(-3, 4)] * 3)
put("misocp_value", best[0])
put("misocp_x", best[1])

# infeasible MIPs: 2 x == 1 with x integer; 0.2 <= x <= 0.8 integer
xinf = cp.Variable(integer=True)
ip = cp.Problem(cp.Minimize(xinf), [2 * xinf == 1])
ip.solve(solver=cp.HIGHS)
put("inf1_status", ip.status == "infeasible")

with open(OUT, "w") as f:
    f.write("\n".join(lines) + "\n")
print("wrote", len(lines), "lines to", OUT)
