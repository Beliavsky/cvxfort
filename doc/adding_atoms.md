# Adding an atom to cvxfort

An atom is a node kind of the expression pool (`cvf_expression`). Affine atoms are core kinds
(`k_add` ... `k_linmap`) whose rules live in `cvf_expression` and whose coefficients are built in
`cvf_linop`. Nonlinear atoms (norms, `exp`, `log`, `quad_form`, ...) are *registered* at run time
and need no change to the core modules. `src/cvf_atoms_quad.f90` (quad_over_lin, sum_squares,
quad_form) is the worked example to copy.

## 1. DCP rules and numeric value (cvxpy's `Atom` methods)

Fill a `type(atom_rules)` with procedure pointers and register it once:

```fortran
integer, save :: k_myatom = 0

subroutine init_atoms()
type(atom_rules) :: r
if (k_myatom > 0) return
r = atom_rules()
r%name = 'myatom'
r%atom_convex => my_convex      ! logical function(id): is_atom_convex
r%atom_concave => my_concave    ! logical function(id): is_atom_concave
r%incr => my_incr               ! logical function(id, i): is_incr(i), i = 1, 2, ...
r%decr => my_decr               ! logical function(id, i): is_decr(i)
r%sign => my_sign               ! subroutine(id, nonneg, nonpos): sign_from_args
r%numeric => my_numeric         ! function(id, vals) -> real(dp) (rows, cols)
r%quadratic => my_quadratic     ! optional: is_quadratic (default: is_affine)
r%quad_term => my_quad_term     ! optional: has_quadratic_term (default: .false.)
k_myatom = register_atom(r)
call register_canon(k_myatom, cone=my_cone_canon, quad=my_quad_canon)  ! see 2.
end subroutine init_atoms
```

The functions receive the node id; the node's arguments are `pool(id)%args(:)` (node ids),
its shape `pool(id)%rows`, `pool(id)%cols`, and atom data may be stored in `pool(id)%ipar`
(integers), `pool(id)%rpar` (reals) and `pool(id)%sdata` (a sparse matrix) when the node is
created. Use `is_nonneg_id`, `is_nonpos_id`, `is_constant_id`, `is_affine_id`, `is_convex_id`,
`is_psd_id`, ... on the arguments. `numeric` receives the argument values as
`type(dense_array) :: vals(:)` (`vals(i)%a(:, :)`).

The generic DCP composition rule (cvxpy's `Atom.is_convex`) is applied by the core: the node is
convex if it is constant, or the atom is convex and every argument is affine, or convex where
the atom is increasing, or concave where it is decreasing (and symmetrically for concave).
Signs and curvatures are cached in the node.

The constructor checks the arguments, calls `init_atoms()` and creates the node:

```fortran
type(expr) function myatom(x) result(e)
type(expr), intent(in) :: x
call init_atoms()
e%id = new_node(k_myatom, 1, 1, args=[x%id], rpar=[p])
end function myatom
```

Never keep a pointer into `pool` across a call that creates nodes (`new_node`, any operator or
constructor): the pool may be reallocated. Copy components to locals first.

## 2. Canonicalizers (cvxpy's `reductions/dcp2cone/canonicalizers`)

A canonicalizer has the interface `canon_fn` of `cvf_canon`:

```fortran
subroutine my_cone_canon(id, args, out, cons)
integer, intent(in) :: id                       ! the original node (for its data)
type(expr), intent(in) :: args(:)               ! the canonicalized arguments
type(expr), intent(out) :: out                  ! affine replacement of the node
type(constraint), allocatable, intent(out) :: cons(:)  ! new constraints
```

It builds new variables with `variable(...)` and constraints with the relational operators and
cone constructors (`==`, `<=`, `>=`, `soc`, `psd`, `expcone`, `powcone3d`, `zero`, `nonneg`).
Write them in the same order as cvxpy's canonicalizer: the order of the new variables and
constraints determines the stuffed data, which the tests compare with cvxpy.

The optional `quad` canonicalizer is used instead when the problem's objective has a quadratic
term and the node is in the affine head of the objective (cvxpy's `QUAD_CANON_METHODS`); it may
return `symbolic_quad_form(t, P, mode, nonneg)` terms (from `cvf_atoms_quad`), which become the
matrix P of the QP. It can fall back to the cone canonicalizer (see `qol_quad_canon`).

Register both with `register_canon(kind, cone=..., quad=...)`. An atom that is affine for
cvxpy's Dcp2Cone (not in its `CANON_METHODS`, e.g. `nonneg_wrap`) is registered with
`affine=.true.`: its arguments then inherit `affine_above`, and `cone` returns the copy of the
node with its canonicalized arguments (or the argument itself for a wrapper).

Structurally identical subtrees are canonicalized once (cvxpy's subexpression cache,
`reductions/subexpr_cache.py`; `expr_key` and `canon_tree` in `cvf_canon`): the key of a node
is its kind, shape, `ipar`, `rpar`, `sdata` and the keys of its arguments, so all data that
distinguish two nodes of the atom must be stored there (as cvxpy's `get_data()`). The key also
holds `affine_above` when a quadratic-objective canonicalizer could fire in the subtree, so
the cone and quad canonicalizations of the same subtree are kept apart. An atom that cvxpy
writes as a composite expression (e.g. `loggamma`) is best built as that expression, so that
its parts are shared with the same subexpressions elsewhere in the problem.

## 3. Coefficient extraction

Nothing to do for nonlinear atoms: canonicalization replaces them by affine expressions before
the coefficient backend (`cvf_linop%affine_coeffs`) runs.

For a new *affine* atom, either

* compose existing affine atoms (preferred), or
* use `linear_map(x, M, rows, cols)` (`k_linmap`): vec(out) = M vec(x) for a sparse M, or
* add a core kind: a `k_...` constant in `cvf_expression` (with its sign, monotonicity and
  numeric value in `sign_of`, `is_incr_id`, `is_decr_id`, `evaluate`, and `kind_name`), its
  constructor in `cvf_atoms_affine`, and its matrices L_i (vec(out) = sum_i L_i vec(arg_i)) in
  `arg_map` of `cvf_linop`.

## 4. Parameters and DPP

A DPP problem is canonicalized once with its parameters kept symbolic, and later solves only
re-apply the parameter-to-data map (`cvf_canon`'s `apply_parameters`). DPP checks run the
ordinary DCP rules inside a DPP scope (`set_dpp_scope`, `dpp_scope_active()`), in which
`is_constant_id` is `.false.` for parameters. So:

* If the atom needs an argument to be constant (cvxpy's `self.args[i].is_constant()` in
  `is_atom_convex`), test it with `is_constant_id` inside `atom_convex`/`atom_concave`, not
  only in the constructor; a parameter there then makes the problem non-DPP, as in cvxpy
  (see `qf_convex` in `cvf_atoms_quad`).
* Translate cvxpy's explicit DPP branches (`if u.scopes.dpp_scope_active(): ...`) with
  `dpp_scope_active()`, `is_param_free_id` and `is_param_affine_id` (see `qol_convex`).
* A canonicalizer may read the value of an argument (`value(args(i))`) only if the DPP rules
  guarantee that argument is parameter-free; otherwise the cached data would hold that value.
* In DPP problems constant subtrees that contain parameters are canonicalized too (cvxpy's
  `canonicalize_params`), so a canonicalizer may receive parameter-affine arguments.

## 5. Tests

Add the atom to a problem in `tools/ref_core.py` (or a new `tools/ref_<area>.py`) to compare the
stuffed data (`A`, `b`, `q`, `P`, cones) and the solution with cvxpy solving with CLARABEL.

## 6. DGP and DQCP rules

Log-log curvature (cvxpy's `is_atom_log_log_convex/concave`) and the log-log canonicalizers
are tables in `cvf_dgp` (`atom_ll`, `atom_canon`), keyed by node kind for the core affine kinds
and by the registered atom name otherwise. Likewise the quasiconvexity of atoms
(`is_atom_quasiconvex/quasiconcave`, default `is_atom_convex_id/is_atom_concave_id`), their
inverses and sublevel/superlevel sets are in `cvf_dqcp` (`atom_qcvx`, `atom_qccv`,
`invertible`, `inverse`, `sublevel`, `superlevel`). A new atom that takes part in DGP or DQCP
adds its name there; atoms that are neither convex nor concave (prod, pf_eigenvalue, ceil,
length, ...) are registered with `atom_convex`/`atom_concave` returning `.false.` and no
canonicalizer (`cvf_atoms_dgp`, `cvf_atoms_dqcp`).
