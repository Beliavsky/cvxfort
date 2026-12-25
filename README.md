# cvxfort

**Convex optimization modeling in modern Fortran.** cvxfort is a translation of
[cvxpy](https://github.com/cvxpy/cvxpy) (Apache License 2.0), packaged for the
[Fortran Package Manager](https://fpm.fortran-lang.org). It is not affiliated with or endorsed
by the cvxpy project.

You write a problem with variables, parameters, operators and atoms; cvxfort checks it with
cvxpy's disciplined convex programming (DCP) rules, rewrites it as a cone program and solves it
with a native Fortran translation of the Clarabel interior-point solver. It needs only a
Fortran 2018 compiler (developed with gfortran 16) and no external libraries.

```fortran
use cvxfort
type(expr) :: x
type(problem) :: prob
x = variable(4, nonneg=.true.)
prob = problem(minimize(matmul(cost, x)), [matmul(content, x) >= req, x <= 10.0_dp])
call prob%solve()
print *, prob%status, prob%value, x%value_vec()
```

## Building

```
fpm build
fpm test
fpm run --example portfolio
```

The examples in `example/` (run each with `fpm run --example <name>`; the cvxpy values are
in comments at their ends):

| Example | Problem |
|---|---|
| `portfolio` | Markowitz portfolio, long-only with a budget, re-solved for several risk aversions (a DPP parameter) |
| `lasso_path` | Lasso regularization path over 20 values of a parameter, with timings of the DPP re-solves |
| `constrained_lsq` | least squares with bounds and an equality constraint (a QP) |
| `gp_box` | geometric program: box of largest volume, `solve(gp=.true.)` |
| `qcp` | quasiconvex program (cvxpy's DQCP tutorial), `solve(qcp=.true.)` |
| `sdp_maxcut` | semidefinite relaxation of max-cut, rounded and compared with enumeration |
| `mip_knapsack` | 0-1 knapsack by branch and bound |
| `complex_lsq` | complex least squares |
| `entropy_logistic` | maximum-entropy distribution and regularized logistic regression (exponential cones) |

## Features

| Area | cvxpy | cvxfort modules |
|---|---|---|
| Expressions, variables, parameters, constants, affine atoms | `expressions`, `atoms/affine` | `cvf_expression`, `cvf_atoms_affine` |
| Constraints: equality, inequality, SOC, PSD, exponential and power cones | `constraints` | `cvf_constraint` |
| Problems, reduction to cone form, coefficient extraction | `problems`, `reductions`, `lin_ops`, `cvxcore` | `cvf_problem`, `cvf_canon`, `cvf_linop` |
| Quadratic atoms | `quad_form`, `sum_squares`, `quad_over_lin` | `cvf_atoms_quad` |
| Piecewise-linear, norm and power atoms | `atoms`, `eliminate_pwl`, `power_tools` | `cvf_atoms_pwl`, `cvf_atoms_norm`, `cvf_atoms_power`, `cvf_power_tools` |
| Exponential-cone and PSD atoms | `exp`, `log`, `entr`, `log_det`, `lambda_max`, ... | `cvf_atoms_exp`, `cvf_atoms_psd` |
| Parameters and fast re-solves (DPP) | `reductions/eval_params`, parametrized stuffing | `cvf_canon`, `cvf_linop` |
| Mixed-integer problems (branch and bound on Clarabel) | delegated to MIP solvers | `cvf_branch_and_bound` |
| Complex numbers | `complex2real` | `cvf_complex` |
| Geometric programming (DGP) | `dgp2dcp` | `cvf_atoms_dgp`, `cvf_dgp`, `solve(gp=.true.)` |
| Quasiconvex programming (DQCP) | `dqcp2dcp`, bisection | `cvf_atoms_dqcp`, `cvf_dqcp`, `solve(qcp=.true.)` |
| Transforms: scalarization of several objectives, indicator | `transforms` | `cvf_transforms` |
| Conic solver | Clarabel | `cvf_clarabel*`, `cvf_qdldl`, `cvf_amd`, `cvf_sparse` |

`doc/adding_atoms.md` explains how to add an atom.

## Differences from cvxpy

- Shapes are scalars, vectors (columns) and matrices; indices are 1-based and `dim=1` means
  cvxpy's `axis=0`. Concatenate vectors with `vstack`.
- `*` is elementwise; matrix products use `matmul` or `.mm.` (which has the lowest operator
  precedence, so write `(a .mm. x) + b`).
- Some functions are renamed to avoid Fortran clashes, e.g. `neg_part` (cvxpy `neg`), `expcone`,
  `powcone3d`, and `c`-prefixed versions for complex expressions (`ctrace`, `csum_squares`, ...).
- Only Clarabel is available; mixed-integer problems use cvxfort's own branch and bound, which
  suits small and medium problems.
- Not translated: plotting/printing helpers, other solver interfaces, N-d arrays, `perspective`,
  `suppfunc`, `partial_optimize`, `linearize` (cvxfort has no gradients), the nonlinear
  (`nlp`) interface, and differentiation through solutions.

## Tests

Each test program compares cvxfort with cvxpy 1.9.4 solving the same problems with Clarabel:
the stuffed problem data (A, b, P, q, cones) at 1e-10 and the solutions, optimal values and
duals at about 1e-6 (looser for some exponential-cone problems, where the variables are only
determined to about the square root of the solver tolerance). The reference values are written
by the scripts in `tools/`.

## License

MIT for the Fortran code (see `LICENSE`); the parts derived from cvxpy keep cvxpy's Apache 2.0
license (`LICENSES/cvxpy-Apache-2.0.txt`). See `THIRD_PARTY_NOTICES.md`.
