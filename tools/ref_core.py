"""Reference values for test/test_core.f90: problems built with cvxpy and solved with CLARABEL.

For each problem <p> the file test/reference_core.txt holds
    <p>_in_*      input data (vectors, matrices row by row) used to build the same problem
    <p>_dims      n m (columns and rows of A)
    <p>_A, <p>_P  dense matrices row by row (P: zeros when cvxpy's data has no 'P')
    <p>_b, <p>_q, <p>_offset
    <p>_cones     (kind, dim, alpha) per Clarabel cone: 1 zero, 2 nonneg, 3 soc, 4 exp,
                  5 pow (alpha), 7 psd triangle (dim = order)
    <p>_status    1 optimal, 2 infeasible, 3 unbounded, 4 optimal_inaccurate
    <p>_value     optimal value
    <p>_x<k>      value of the k-th variable (column-major)
    <p>_d<k>      dual value of the k-th constraint, in cvxfort's layout (column-major):
                  the constraint's shape; SOC: (cone size x cones), column j = (t_j, x_j);
                  exponential and power cones: (3 x cones), row k = duals of argument k
Run with c:/fortran/fskfolio/.venv/Scripts/python tools/ref_core.py (cvxpy 1.9.4).
"""
import os

import cvxpy as cp
import numpy as np

OUT = os.path.join(os.path.dirname(__file__), "..", "test", "reference_core.txt")
lines = []
STATUS = {"optimal": 1, "infeasible": 2, "unbounded": 3, "optimal_inaccurate": 4}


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


def record(name, prob, variables, constraints, data_only=False):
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
    if data_only:
        return
    prob.solve(solver=cp.CLARABEL)
    put(name + "_status", STATUS[prob.status])
    put(name + "_value", prob.value)
    if prob.status in ("optimal", "optimal_inaccurate"):
        for k, v in enumerate(variables):
            put(f"{name}_x{k + 1}", np.asarray(v.value).ravel(order="F"))
        for k, c in enumerate(constraints):
            put(f"{name}_d{k + 1}", dual_layout(c))


rng = np.random.default_rng(12345)

# 1. diet LP: nonneg attribute, matrix product, >= and <=
content = np.array([[65.0, 150, 110, 160], [8, 8, 7, 4], [1, 8, 9, 0.5]])
cost = np.array([2.0, 3.5, 8.0, 1.5])
req = np.array([2000.0, 55, 20])
x = cp.Variable(4, nonneg=True)
cons = [content @ x >= req, x <= 10]
record("diet", cp.Problem(cp.Minimize(cost @ x), cons), [x], cons)

# 2. transportation: matrix variable, sums along rows and columns, multiply
C = rng.uniform(1, 10, (3, 4))
supply = np.array([30.0, 25, 45])
demand = np.array([20.0, 30, 25, 15])
put_mat("transp_in_C", C)
put("transp_in_supply", supply)
put("transp_in_demand", demand)
X = cp.Variable((3, 4), nonneg=True)
cons = [cp.sum(X, axis=1) <= supply, cp.sum(X, axis=0) == demand]
record("transp", cp.Problem(cp.Minimize(cp.sum(cp.multiply(C, X))), cons), [X], cons)

# 3. bounds: array bounds with infinite entries and scalar bounds
c = rng.normal(size=5)
lb = np.array([-1.0, -np.inf, 0.0, -2.0, -np.inf])
ub = np.array([1.0, 2.0, np.inf, 3.0, 4.0])
put("bounds_in_c", c)
x = cp.Variable(5, bounds=[lb, ub])
y = cp.Variable(2, bounds=[-1.0, 1.0])
cons = [cp.sum(x) + cp.sum(y) == 1, x[1] >= -3, x[4] >= -1]
record("bounds", cp.Problem(cp.Minimize(c @ x + np.array([1.0, -1.0]) @ y), cons),
       [x, y], cons)

# 4. equality-constrained LP
A = rng.normal(size=(3, 6))
x0 = rng.uniform(0.5, 1.5, 6)
b = A @ x0
c = rng.uniform(0.1, 1.0, 6)
put_mat("eqlp_in_A", A)
put("eqlp_in_b", b)
put("eqlp_in_c", c)
x = cp.Variable(6)
cons = [A @ x == b, x >= 0, x <= 5]
record("eqlp", cp.Problem(cp.Minimize(c @ x), cons), [x], cons)

# 5. least squares: sum_squares of an affine expression (new variable, P = 2I)
A = rng.normal(size=(8, 4))
b = rng.normal(size=8)
put_mat("lsq_in_A", A)
put("lsq_in_b", b)
x = cp.Variable(4)
cons = [cp.sum(x) <= 1]
record("lsq", cp.Problem(cp.Minimize(cp.sum_squares(A @ x - b)), cons), [x], cons)

# 6. quad_form of a variable with a linear term
M = rng.normal(size=(4, 4))
P = M @ M.T + 0.1 * np.eye(4)
q = rng.normal(size=4)
put_mat("qp_in_P", P)
put("qp_in_q", q)
x = cp.Variable(4)
cons = [cp.sum(x) == 1, x >= 0]
record("qp", cp.Problem(cp.Minimize(cp.quad_form(x, P) + q @ x), cons), [x], cons)

# 7. sum_squares of a variable, scaled, plus quad_form of an affine expression, maximize
G = rng.normal(size=(3, 3))
h = rng.uniform(1, 2, 3)
B = rng.normal(size=(2, 3))
Q = np.array([[2.0, 0.5], [0.5, 1.0]])
put_mat("qp2_in_G", G)
put("qp2_in_h", h)
put_mat("qp2_in_B", B)
put_mat("qp2_in_Q", Q)
x = cp.Variable(3)
cons = [G @ x <= h]
obj = cp.Maximize(-0.5 * cp.sum_squares(x) - cp.quad_form(B @ x, Q) + np.ones(3) @ x)
record("qp2", cp.Problem(obj, cons), [x], cons)

# 8. matrix variable with slicing, indexing, transpose, trace, reshape, vec
D = rng.normal(size=(3, 4))
put_mat("mat_in_D", D)
X = cp.Variable((3, 4))
cons = [X >= -1, X <= 2, X[0, :] + X[1, :] >= 0.5, X.T @ np.ones(3) <= 3,
        X[1:3, 1:3] == np.array([[0.5, 0.25], [1.0, -0.5]]), X[2, 3] <= 0,
        cp.trace(X[:, 0:3]) >= 1, cp.reshape(X, (6, 2), order="F")[5, 1] >= -0.5,
        cp.vec(X, order="F")[0] <= 1.5]
record("mat", cp.Problem(cp.Minimize(cp.sum(cp.multiply(D, X)) + X[2, 0]), cons), [X], cons)

# 9. hstack, vstack, bmat
x = cp.Variable(3)
y = cp.Variable(2)
Z = cp.Variable((2, 2))
c1 = rng.normal(size=5)
put("stack_in_c", c1)
cons = [cp.hstack([x, y]) >= -1, cp.hstack([x, y]) <= 1,
        cp.vstack([Z, np.ones((1, 2))]) <= 2,
        cp.hstack([Z, Z.T]) >= -2,
        cp.bmat([[Z, np.zeros((2, 1))], [np.ones((1, 2)), cp.reshape(x[0], (1, 1), order="F")]]) >= -0.5]
obj = cp.Minimize(c1 @ cp.hstack([x, y]) + cp.sum(Z))
record("stack", cp.Problem(obj, cons), [x, y, Z], cons)

# 10. symmetric variable (upper-triangle representation)
C = rng.normal(size=(3, 3))
C = C + C.T
put_mat("sym_in_C", C)
S = cp.Variable((3, 3), symmetric=True)
cons = [cp.diag(S) == 1, S >= -1, S <= 1]
record("sym", cp.Problem(cp.Minimize(cp.trace(C @ S)), cons), [S], cons)

# 11. PSD variable: smallest eigenvalue
S = cp.Variable((3, 3), PSD=True)
cons = [cp.trace(S) == 1]
record("psdvar", cp.Problem(cp.Minimize(cp.trace(C @ S)), cons), [S], cons)

# 12. maximize an LP
A = rng.uniform(0.5, 2, (3, 4))
b = np.array([4.0, 5, 6])
c = rng.uniform(1, 2, 4)
put_mat("maxlp_in_A", A)
put("maxlp_in_b", b)
put("maxlp_in_c", c)
x = cp.Variable(4)
cons = [A @ x <= b, x >= 0]
record("maxlp", cp.Problem(cp.Maximize(c @ x), cons), [x], cons)

# 13. infeasible and unbounded LPs
x = cp.Variable(2)
cons = [x >= 1, cp.sum(x) <= 1]
record("infeas", cp.Problem(cp.Minimize(cp.sum(x)), cons), [x], cons)
x = cp.Variable(2)
cons = [x <= 1]
record("unbnd", cp.Problem(cp.Minimize(cp.sum(x)), cons), [x], cons)
x = cp.Variable()
cons = [x >= 0]
record("unbndmax", cp.Problem(cp.Maximize(x), cons), [x], cons)

# 14. SOC constraint (constraint level) with several cones (axis 0 and 1)
c = rng.normal(size=3)
put("soc_in_c", c)
x = cp.Variable(3)
Y = cp.Variable((2, 3))
cons = [cp.SOC(cp.Constant(1.0), x), x[0] >= -0.5,
        cp.SOC(np.array([1.0, 2.0, 3.0]), Y, axis=0), cp.SOC(x[0:2] + 2, Y, axis=1)]
record("soc", cp.Problem(cp.Minimize(c @ x + cp.sum(Y)), cons), [x, Y], cons)

# 15. PSD constraint (constraint level)
X = cp.Variable((2, 2))
Cm = np.array([[1.0, 0.3], [0.3, 2.0]])
cons = [X == X.T, X >> 0, cp.trace(X) == 1, X[0, 1] >= -0.2]
record("psd", cp.Problem(cp.Minimize(cp.trace(Cm @ X)), cons), [X], cons)

# 16. exponential and power cones
x = cp.Variable(2)
z = cp.Variable(2)
cons = [cp.constraints.ExpCone(x, np.ones(2), z), z <= np.array([2.0, 3.0])]
record("expc", cp.Problem(cp.Maximize(cp.sum(x)), cons), [x, z], cons)
x = cp.Variable(2)
y = cp.Variable(2)
w = cp.Variable(2)
cons = [cp.constraints.PowCone3D(x, y, w, np.array([0.3, 0.6])), x <= 2, y <= 3]
record("powc", cp.Problem(cp.Maximize(cp.sum(w)), cons), [x, y, w], cons)

# 17. sum_squares and quad_form in constraints (conic canonicalization), affine objective
c = rng.normal(size=3)
put("ssq_in_c", c)
x = cp.Variable(3)
cons = [cp.sum_squares(x) <= 1, cp.quad_form(x, np.diag([1.0, 2.0, 3.0])) <= 1.5]
record("ssq", cp.Problem(cp.Minimize(c @ x), cons), [x], cons)

# 18. kron, conv, cumsum, diag, upper_tri, nonpos variable and parameter
K = np.array([[1.0, 2.0], [0.5, -1.0]])
put_mat("misc_in_K", K)
u = cp.Variable((2, 1))
v = cp.Variable(3, nonpos=True)
p = cp.Parameter(3)
p.value = np.array([0.5, -0.25, 1.0])
W = cp.Variable((3, 3))
cons = [cp.kron(K, u) <= 1, cp.kron(u, K) >= -1, cp.conv(np.array([1.0, 2.0]), v) >= -3,
        cp.cumsum(v) >= -2, cp.diag(W) == p, cp.upper_tri(W) == np.array([[0.1], [0.2], [0.3]]),
        W[1, 0] == W[0, 1], W[2, 0] == 0, W[2, 1] == 0, cp.diag(v) <= 0.5]
obj = cp.Minimize(cp.sum(u) - cp.sum(v) + cp.sum(cp.cumsum(u, axis=0)) + p @ v)
record("misc", cp.Problem(obj, cons), [u, v, W], cons)

# 19. QP with a parameter and data-only check of an NSD variable
p = cp.Parameter(3)
p.value = np.array([1.0, -2.0, 0.5])
x = cp.Variable(3)
cons = [x >= -1]
record("param", cp.Problem(cp.Minimize(cp.sum_squares(x - p) + 2 * x[0]), cons), [x], cons)
N = cp.Variable((2, 2), NSD=True)
cons = [cp.trace(N) >= -1]
record("nsd", cp.Problem(cp.Maximize(N[0, 1]), cons), [N], cons)

# 20. quad_form in constraints with non-diagonal P (conic path: cvxpy's LDL decomposition,
#     decomp_quad): positive definite (with a Bunch-Kaufman interchange), singular PSD, and
#     negative definite in a concave use
Ppd = np.array([[0.01, 1.0, 0.0], [1.0, 200.0, 0.5], [0.0, 0.5, 3.0]])
Pq3 = np.array([[2.0, 0.3, 0.1], [0.3, 1.5, -0.2], [0.1, -0.2, 1.0]])
Bs = np.array([[1.0, 2.0], [0.0, 1.0], [1.0, -1.0]])
Psing = Bs @ Bs.T
Nnd = -np.array([[4.0, 1.0, -0.5], [1.0, 3.0, 0.25], [-0.5, 0.25, 2.0]])
cq = np.array([1.0, -0.5, 0.25])
for nm, P in (("qfc_in_Ppd", Ppd), ("qfc_in_Pq", Pq3), ("qfc_in_Psing", Psing),
              ("qfc_in_N", Nnd)):
    put_mat(nm, P)
put("qfc_in_c", cq)
x = cp.Variable(3)
cons = [cp.quad_form(x, Ppd) <= 1.5, cp.quad_form(x - 0.5, Pq3) <= 2]
record("qfpd", cp.Problem(cp.Minimize(cq @ x), cons), [x], cons)
x = cp.Variable(3)
cons = [cp.quad_form(x, Psing) <= 1, x >= -1, x <= 1]
record("qfsing", cp.Problem(cp.Minimize(cq @ x), cons), [x], cons)
x = cp.Variable(3)
cons = [cp.quad_form(x + 0.25, Nnd) >= -2]
record("qfnsd", cp.Problem(cp.Maximize(cq @ x), cons), [x], cons)

with open(OUT, "w") as f:
    f.write("\n".join(lines) + "\n")
print("wrote", OUT, len(lines), "lines")
