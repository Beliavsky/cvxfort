# cvxfort coding conventions

cvxfort translates cvxpy (Python, `c:\python3\code\public_domain\github\cvxpy\cvxpy`) into modern
Fortran (2018) as an fpm package. Build with gfortran 16.2 (on the PATH) and
`c:\downloads\fpm.exe`. Python with cvxpy 1.9 and clarabel for reference values:
`c:/fortran/fskfolio/.venv/Scripts/python` (the local cvxpy source may be newer; translate from
the source, and note any behaviour that differs from the installed 1.9 used for references).

## Layout

- `src/cvf_<area>.f90`: one module per area; module name = file name. The umbrella module
  `src/cvxfort.f90` (maintained by the integrator) re-exports the public API.
- `test/test_<area>.f90` using `cvf_test_utils` (`load_reference`, `ref`, `ref_matrix`, `check`,
  `check_true`, `finish_tests`); `tools/ref_<area>.py` writes `test/reference_<area>.txt`
  ("name n v1 ... vn" per line, matrices row by row, numpy order).
- Existing modules: `cvf_kinds` (dp, nan, raise_error, error codes), `cvf_linalg` (dense
  Cholesky/LU/eigh/pinv), `cvf_sparse` (csc_matrix and operations), `cvf_amd`, `cvf_qdldl`,
  `cvf_clarabel*` (conic solver: `clarabel_solve(p, q, a, b, cones, solution, settings)`,
  cones zero/nonneg/soc/exp/pow/genpow/psd_triangle; settings%verbose defaults to .true.),
  `cvf_branch_and_bound` (mixed-integer problems over Clarabel relaxations, called by
  `problem%solve`), `cvf_complex` (complex expressions `type(cexpr)`: cvxpy's Complex2Real
  applied when each complex expression is built, so problems stay real; complex constraints
  `type(cconstraint)` pass their real constraints `%cons` to `problem`). `cvf_ldl` (Bunch-Kaufman LDL'
  and cvxpy's `decomp_quad`, used by quad_form's conic canonicalizer), `cvf_transforms`
  (indicator, scalarizations of several objectives, objective arithmetic). DPP: see
  doc/adding_atoms.md section 4.

## Style

- `implicit none`, `private` by default with explicit `public` lists, `real(kind=dp)`,
  3-space indentation, lines under 100 characters, lower case, `!>` doc comments; module headers
  name the cvxpy files translated.
- Self-contained: no external libraries or fpm dependencies. Errors: `raise_error(code, msg,
  stat)` from `cvf_kinds`, which stops when `stat` is absent.
- Shapes are limited to scalars, vectors and matrices (cvxpy's N-d arrays are out of scope);
  vectors are column vectors, Fortran column-major order maps to cvxpy's order='F'.
- Expressions are handles (`type(expr)`) to nodes in a module-level pool, so that copying an
  expression is cheap and avoids deep copies of polymorphic objects (which gfortran mishandles).
- Commit messages carry no Co-Authored-By or other attribution lines.

## Tests

- Compare stuffed problem data (A, b, P, q, cones) at rtol ~1e-10 and solutions (values, duals,
  optimal value) at ~1e-6 with cvxpy solving the same problem with CLARABEL.
- `fpm test` must pass before committing.
