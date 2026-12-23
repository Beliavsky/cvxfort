"""Reference values for test/test_complex.f90: complex expressions and problems (cvxpy's
complex2real reduction) built with cvxpy 1.9.4 and solved with CLARABEL.

test/reference_complex.txt holds
    e_<name>_re, e_<name>_im   value of a complex expression on fixed data (column-major)
    e_<name>_flags             is_real, is_imag, is_complex, is_hermitian (1/0)
and for each problem <p>
    <p>_dims, <p>_A, <p>_b, <p>_q, <p>_P, <p>_offset, <p>_cones   as in tools/ref_core.py
    <p>_status, <p>_value
    <p>_x<k>_re, <p>_x<k>_im   value of the k-th variable (column-major)
    <p>_d<k>_re, <p>_d<k>_im   dual value of the k-th constraint (column-major)
The input data are generated here and written as <name>_re / <name>_im entries too.
Run with c:/fortran/fskfolio/.venv/Scripts/python tools/ref_complex.py
"""
import os

import cvxpy as cp
import numpy as np

OUT = os.path.join(os.path.dirname(__file__), "..", "test", "reference_complex.txt")
lines = []
STATUS = {"optimal": 1, "infeasible": 2, "unbounded": 3, "optimal_inaccurate": 4}


def put(name, v):
    v = np.atleast_1d(np.asarray(v, dtype=float)).ravel()
    lines.append(f"{name} {v.size} " + " ".join(repr(float(x)) for x in v))


def put_mat(name, m):
    put(name, np.asarray(m, dtype=float).ravel(order="C"))


def put_c(name, v):
    """complex data, column-major, as <name>_re and <name>_im"""
    v = np.asarray(v, dtype=complex).ravel(order="F")
    put(name + "_re", v.real)
    put(name + "_im", v.imag)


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
    put(name + "_cones", cones)
    prob.solve(solver=cp.CLARABEL)
    put(name + "_status", STATUS[prob.status])
    put(name + "_value", prob.value)
    for k, v in enumerate(variables):
        put_c(f"{name}_x{k + 1}", v.value)
    for k, c in enumerate(constraints):
        put_c(f"{name}_d{k + 1}", c.dual_value)


def flags(e):
    return [e.is_real(), e.is_imag(), e.is_complex(), e.is_hermitian()]


def expr(name, e):
    put_c(f"e_{name}", e.value)
    put(f"e_{name}_flags", flags(e))


rng = np.random.default_rng(7)


def crand(*shape):
    return np.round(rng.standard_normal(shape) + 1j * rng.standard_normal(shape), 3)


def herm(n, psd=False):
    M = crand(n, n)
    H = (M + M.conj().T) / 2
    if psd:
        H = M @ M.conj().T / 2 + 0.1 * np.eye(n)
    return H


# ============================ expressions on fixed data ==================================
Zv = crand(2, 3)
zv = crand(3)
Hv = herm(3)
Bv = crand(3, 2)
put_c("Zv", Zv)
put_c("zv", zv)
put_c("Hv", Hv)
put_c("Bv", Bv)
Z = cp.Variable((2, 3), complex=True)
z = cp.Variable(3, complex=True)
H = cp.Variable((3, 3), hermitian=True)
w = cp.Variable(3, imag=True)
Z.value, z.value, H.value, w.value = Zv, zv, Hv, 1j * zv.imag
expr("conj", cp.conj(Z))
expr("H", Z.H)
expr("T", Z.T)
expr("real", cp.real(Z))
expr("imag", cp.imag(Z))
expr("matmul", Z @ Bv)
expr("mul", cp.multiply(Bv.T, Z))
expr("div", Z / (1 + 2j))
expr("sum", cp.sum(Z, axis=0))
expr("trace", cp.trace(H))
expr("traceZB", cp.trace(Z @ Bv))
expr("kron", cp.kron(Bv[:2, :], Z[:, :1]))
expr("diag", cp.diag(H))
expr("abs", cp.abs(Z))
expr("absw", cp.abs(w))
expr("norm2", cp.norm(z, 2))
expr("norm1", cp.norm1(z))
expr("normi", cp.norm_inf(z))
expr("ssq", cp.sum_squares(Z))
expr("HH", H + H.H)
expr("idx", Z[1, 0:2])
expr("hstack", cp.hstack([Z, Bv.T]))
expr("w2", cp.multiply(w, w))
expr("rH", cp.real(H))
Pqf = herm(3, psd=True)
put_c("Pqf", Pqf)
expr("qf", cp.quad_form(z, Pqf))

# ============================ complex least squares (QP path) ============================
A = crand(4, 3)
b = crand(4)
put_c("cls_in_A", A)
put_c("cls_in_b", b)
x = cp.Variable(3, complex=True)
record("cls", cp.Problem(cp.Minimize(cp.sum_squares(A @ x - b))), [x], [])

# ============================ minimum-norm solution (SOC, complex equality) ==============
A = crand(2, 4)
b = crand(2)
put_c("cmn_in_A", A)
put_c("cmn_in_b", b)
x = cp.Variable(4, complex=True)
cons = [A @ x == b]
record("cmn", cp.Problem(cp.Minimize(cp.norm(x, 2)), cons), [x], cons)

# ============================ phase-retrieval-like (abs of complex entries) ===============
A = crand(4, 3)
b = crand(4)
c = crand(3)
put_c("cph_in_A", A)
put_c("cph_in_b", b)
put_c("cph_in_c", c)
zz = cp.Variable(3, complex=True)
cons = [cp.abs(A @ zz - b) <= 1.5, cp.abs(zz) <= 2.0]
record("cph", cp.Problem(cp.Maximize(cp.real(cp.sum(cp.multiply(np.conj(c), zz)))), cons),
       [zz], cons)

# ============================ Hermitian PSD: min trace(X) s.t. X >> A ====================
Ah = herm(3)
put_c("cpsd_in_A", Ah)
X = cp.Variable((3, 3), hermitian=True)
cons = [X >> Ah]
record("cpsd", cp.Problem(cp.Minimize(cp.real(cp.trace(X))), cons), [X], cons)

# ============================ Hermitian PSD with complex equality ========================
C = herm(3)
put_c("cpe_in_C", C)
X = cp.Variable((3, 3), hermitian=True)
cons = [X >> 0, cp.trace(X) == 1, X[0, 1] == 0.1 + 0.05j]
record("cpe", cp.Problem(cp.Minimize(cp.real(cp.trace(C @ X))), cons), [X], cons)

# ============================ quad_form with Hermitian P, complex equality ===============
P = herm(3, psd=True)
q = crand(3)
put_c("cqf_in_P", P)
put_c("cqf_in_q", q)
x = cp.Variable(3, complex=True)
cons = [cp.sum(x) == 1 + 1j]
record("cqf", cp.Problem(cp.Minimize(cp.quad_form(x, P) - cp.real(q.conj() @ x)), cons),
       [x], cons)

# ============================ imaginary variable, complex parameter (DPP) ================
A = crand(3, 2)
put_c("cpar_in_A", A)
bp = cp.Parameter(3, complex=True)
b1 = crand(3)
b2 = crand(3)
put_c("cpar_in_b1", b1)
put_c("cpar_in_b2", b2)
x = cp.Variable(2, complex=True)
y = cp.Variable(3, imag=True)
cons = [cp.imag(y) <= 0.3, y[0] == 0.1j]
prob = cp.Problem(cp.Minimize(cp.sum_squares(A @ x + y - bp)), cons)
bp.value = b1
record("cpar", prob, [x, y], cons)
bp.value = b2
record("cpar2", prob, [x, y], cons)

# ============================ complex SOC constraint and division =========================
A = crand(3, 2)
b = crand(3)
put_c("csoc_in_A", A)
put_c("csoc_in_b", b)
x = cp.Variable(2, complex=True)
t = cp.Variable()
cons = [cp.SOC(t, (A @ x - b) / (2 - 1j)), cp.real(x[0]) >= 0.2]
record("csoc", cp.Problem(cp.Minimize(t + cp.norm1(x)), cons), [x, t], [cons[1]])

# ============================ Hermitian matrix atoms (PSD atoms of cvf_atoms_psd) =========
Hq = cp.Variable((3, 3), hermitian=True)
Hq.value = Pqf
Zs = cp.Variable((2, 2), complex=True)
Zsv = crand(2, 2)
put_c("Zsv", Zsv)
Zs.value = Zsv
expr("lmax", cp.lambda_max(H))
expr("lmin", cp.lambda_min(H))
expr("lsl", cp.lambda_sum_largest(H, 2))
expr("lss", cp.lambda_sum_smallest(H, 2))
expr("smax", cp.sigma_max(Zs))
expr("nuc", cp.normNuc(Zs))
expr("ldet", cp.log_det(Hq))
expr("vne", cp.von_neumann_entr(Hq))
expr("mfrac", cp.matrix_frac(z, Hq))

# minimize lambda_max(X) + sum_squares(X - A), X Hermitian
A = herm(3)
put_c("clmax_in_A", A)
X = cp.Variable((3, 3), hermitian=True)
record("clmax", cp.Problem(cp.Minimize(cp.lambda_max(X) + cp.sum_squares(X - A))), [X], [])

# maximize log_det(X) s.t. re trace(C X) <= 3, lambda_sum_largest(X, 2) <= 2.5
C = herm(3, psd=True)
put_c("cldet_in_C", C)
X = cp.Variable((3, 3), hermitian=True)
cons = [cp.real(cp.trace(C @ X)) <= 3, cp.lambda_sum_largest(X, 2) <= 2.5]
record("cldet", cp.Problem(cp.Maximize(cp.log_det(X)), cons), [X], cons)

# minimize normNuc(Z) + sigma_max(Z) + sum_squares(Z - B) - lambda_min(H), H = Z + Z^H
B = crand(2, 2)
put_c("cnuc_in_B", B)
Z = cp.Variable((2, 2), complex=True)
obj = cp.normNuc(Z) + cp.sigma_max(Z) + cp.sum_squares(Z - B) - cp.lambda_min(Z + Z.H)
record("cnuc", cp.Problem(cp.Minimize(obj)), [Z], [])

with open(OUT, "w") as f:
    f.write("\n".join(lines) + "\n")
print("wrote", OUT, len(lines), "lines")
