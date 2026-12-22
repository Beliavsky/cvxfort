!> Quadratic atoms: quad_over_lin, sum_squares and quad_form, with their DCP rules, numeric
!> values and canonicalizers, both the conic one (to SOC constraints) and the quadratic one
!> (to SymbolicQuadForm terms, which become the P of a QP objective).  Translated from cvxpy
!> atoms/quad_over_lin.py, atoms/quad_form.py, atoms/sum_squares.py,
!> reductions/dcp2cone/canonicalizers/{quad_over_lin_canon,quad_form_canon}.py and
!> canonicalizers/quad/{quad_over_lin_canon,quad_form_canon}.py.
!>
!> This module is also the worked example of how to add nonlinear atoms (doc/adding_atoms.md):
!> each atom registers its rules with register_atom and its canonicalizers with
!> register_canon the first time one of its constructors is called.
module cvf_atoms_quad
use cvf_kinds, only: dp, raise_error, cvf_value_error
use cvf_sparse, only: csc_matrix, csc_identity, csc_from_dense
use cvf_linalg, only: eigh
use cvf_expression
use cvf_atoms_affine
use cvf_constraint
use cvf_canon, only: register_canon
implicit none
private

public :: quad_over_lin, sum_squares, quad_form, symbolic_quad_form

integer, save :: k_qol = 0, k_qf = 0

interface quad_form
   module procedure quad_form_ee, quad_form_er2
end interface
interface quad_over_lin
   module procedure quad_over_lin_ee, quad_over_lin_er0
end interface

contains

recursive subroutine init_atoms()
type(atom_rules) :: r
if (k_qol > 0) return
r = atom_rules()
r%name = 'quad_over_lin'
r%atom_convex => qol_convex
r%atom_concave => never
r%incr => qol_incr
r%decr => qol_decr
r%sign => nonneg_sign
r%numeric => qol_numeric
r%quadratic => qol_quadratic
r%quad_term => qol_quad_term
k_qol = register_atom(r)
call register_canon(k_qol, cone=qol_cone_canon, quad=qol_quad_canon)
r = atom_rules()
r%name = 'quad_form'
r%atom_convex => qf_convex
r%atom_concave => qf_concave
r%incr => qf_incr
r%decr => qf_decr
r%sign => qf_sign
r%numeric => qf_numeric
r%quadratic => always
r%quad_term => always
k_qf = register_atom(r)
call register_canon(k_qf, cone=qf_cone_canon, quad=qf_quad_canon)
end subroutine init_atoms

recursive logical function always(id)
integer, intent(in) :: id
always = .true.
if (.false.) always = id > 0
end function always

recursive logical function never(id)
integer, intent(in) :: id
never = .false.
if (.false.) never = id > 0
end function never

recursive subroutine nonneg_sign(id, nn, np)
integer, intent(in) :: id
logical, intent(out) :: nn, np
nn = .true.
np = .false.
if (.false.) nn = id > 0
end subroutine nonneg_sign

! ================================ quad_over_lin ==========================================

!> sum of squares of the entries of x divided by the scalar y (convex for y > 0)
recursive type(expr) function quad_over_lin_ee(x, y) result(e)
type(expr), intent(in) :: x, y
call init_atoms()
if (nsize(y) /= 1) call raise_error(cvf_value_error, &
   'The second argument to quad_over_lin must be a scalar.')
e%id = new_node(k_qol, 1, 1, args=[x%id, y%id])
end function quad_over_lin_ee

recursive type(expr) function quad_over_lin_er0(x, y) result(e)
type(expr), intent(in) :: x
real(kind=dp), intent(in) :: y
e = quad_over_lin_ee(x, constant(y))
end function quad_over_lin_er0

!> sum of squares of the entries (cvxpy's sum_squares = quad_over_lin(x, 1))
recursive type(expr) function sum_squares(x) result(e)
type(expr), intent(in) :: x
e = quad_over_lin_ee(x, constant(1.0_dp))
end function sum_squares

!> convex; in a DPP scope only when y is parameter-free (cvxpy's quad_over_lin)
recursive logical function qol_convex(id)
integer, intent(in) :: id
qol_convex = .true.
if (dpp_scope_active()) qol_convex = is_param_free_id(pool(id)%args(2))
end function qol_convex

recursive logical function qol_incr(id, i)
integer, intent(in) :: id, i
qol_incr = i == 1 .and. is_nonneg_id(pool(id)%args(1))
end function qol_incr

recursive logical function qol_decr(id, i)
integer, intent(in) :: id, i
qol_decr = (i == 1 .and. is_nonpos_id(pool(id)%args(1))) .or. i == 2
end function qol_decr

recursive function qol_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
allocate (v(1, 1))
v(1, 1) = sum(vals(1)%a**2)/vals(2)%a(1, 1)
if (.false.) v = id
end function qol_numeric

recursive logical function qol_quadratic(id)
integer, intent(in) :: id
qol_quadratic = is_affine_id(pool(id)%args(1)) .and. is_constant_id(pool(id)%args(2))
end function qol_quadratic

recursive logical function qol_quad_term(id)
integer, intent(in) :: id
qol_quad_term = is_constant_id(pool(id)%args(2))
end function qol_quad_term

!> SymbolicQuadForm(x, P): x a variable; mode 0: the scalar x'Px, mode 1: elementwise
!> diag(P) .* x^2 (shape of x); nonneg marks a nonnegative term
recursive type(expr) function symbolic_quad_form(x, p, mode, nonneg) result(e)
type(expr), intent(in) :: x
type(csc_matrix), intent(in) :: p
integer, intent(in) :: mode
logical, intent(in) :: nonneg
if (mode == 0) then
   e%id = new_node(k_quad_symbolic, 1, 1, args=[x%id], ipar=[0, 0, merge(1, 0, nonneg)], &
      sdata=p)
else
   e%id = new_node(k_quad_symbolic, nrows(x), ncols(x), args=[x%id], &
      ipar=[1, 0, merge(1, 0, nonneg)], sdata=p)
end if
end function symbolic_quad_form

!> the quadratic term of x: x itself if a variable without a dimension-reducing attribute,
!> otherwise a new variable t with the constraint x == t
recursive subroutine quad_variable(x, t, cons)
type(expr), intent(in) :: x
type(expr), intent(out) :: t
type(constraint), allocatable, intent(out) :: cons(:)
if (pool(x%id)%kind == k_variable .and. .not. has_dim_reducing_attr(x%id)) then
   t = x
   allocate (cons(0))
else
   t = variable(nrows(x), ncols(x))
   cons = [x == t]
end if
end subroutine quad_variable

!> quadratic path: SymbolicQuadForm(x, I/y) (cone path if y is not constant)
recursive subroutine qol_quad_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
type(expr) :: t
type(csc_matrix) :: p
real(kind=dp) :: y
if (.not. is_constant_id(args(2)%id)) then
   call qol_cone_canon(id, args, out, cons)
   return
end if
y = value_scalar(args(2))
p = csc_identity(nsize(args(1)), 1.0_dp/y)
call quad_variable(args(1), t, cons)
out = symbolic_quad_form(t, p, 0, y > 0.0_dp)
end subroutine qol_quad_canon

!> conic path: t with SOC(y + t, [y - t; 2 vec(x)])
recursive subroutine qol_cone_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
type(expr) :: t, x, y
x = args(1)
y = args(2)
t = variable(1, 1)
cons = [soc(y + t, vstack([y - t, 2.0_dp*vec(x)]))]
out = t
if (.false.) out%id = id
end subroutine qol_cone_canon

! ================================ quad_form ==============================================

!> x' P x for a vector x and a constant symmetric matrix P
recursive type(expr) function quad_form_ee(x, p) result(e)
type(expr), intent(in) :: x, p
call init_atoms()
if (.not. is_constant_id(p%id)) call raise_error(cvf_value_error, &
   'quad_form: P must be constant')
if (nrows(p) /= ncols(p) .or. nrows(p) /= nsize(x) .or. min(nrows(x), ncols(x)) /= 1) &
   call raise_error(cvf_value_error, 'Invalid dimensions for arguments to quad_form.')
if (.not. is_symmetric_id(p%id)) call raise_error(cvf_value_error, &
   'Quadratic form matrices must be symmetric/Hermitian.')
e%id = new_node(k_qf, 1, 1, args=[x%id, p%id])
end function quad_form_ee

recursive type(expr) function quad_form_er2(x, p) result(e)
type(expr), intent(in) :: x
real(kind=dp), intent(in) :: p(:, :)
e = quad_form_ee(x, constant(p))
end function quad_form_er2

recursive logical function qf_convex(id)
integer, intent(in) :: id
qf_convex = is_constant_id(pool(id)%args(2)) .and. is_psd_id(pool(id)%args(2))
end function qf_convex

recursive logical function qf_concave(id)
integer, intent(in) :: id
qf_concave = is_constant_id(pool(id)%args(2)) .and. is_nsd_id(pool(id)%args(2))
end function qf_concave

recursive logical function qf_incr(id, i)
integer, intent(in) :: id, i
qf_incr = i == 1 .and. is_nonneg_id(pool(id)%args(1)) .and. is_nonneg_id(pool(id)%args(2))
end function qf_incr

recursive logical function qf_decr(id, i)
integer, intent(in) :: id, i
qf_decr = i == 1 .and. is_nonpos_id(pool(id)%args(1)) .and. is_nonneg_id(pool(id)%args(2))
end function qf_decr

recursive subroutine qf_sign(id, nn, np)
integer, intent(in) :: id
logical, intent(out) :: nn, np
nn = is_psd_id(pool(id)%args(2))
np = is_nsd_id(pool(id)%args(2))
end subroutine qf_sign

recursive function qf_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
real(kind=dp), allocatable :: x(:)
allocate (v(1, 1))
x = vecf(vals(1)%a)
v(1, 1) = dot_product(x, matmul(vals(2)%a, x))
if (.false.) v = id
end function qf_numeric

recursive subroutine qf_quad_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
type(expr) :: t
type(csc_matrix) :: p
p = csc_from_dense(value(args(2)))
call quad_variable(args(1), t, cons)
out = symbolic_quad_form(t, p, 0, is_psd_id(args(2)%id))
if (.false.) out%id = id
end subroutine qf_quad_canon

!> conic path (cvxpy's decomp_quad): P = scale (M1 M1' - M2 M2'), x'Px =
!> scale sum_squares(M1' x) for P psd, -scale sum_squares(M2' x) for P nsd
recursive subroutine qf_cone_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
real(kind=dp), allocatable :: p(:, :), w(:), v(:, :), m(:, :)
real(kind=dp) :: scale, cond
integer :: n, i, k
logical :: pos, negv
type(expr) :: t, a(2)
p = value(args(2))
n = size(p, 1)
allocate (w(n), v(n, n))
call eigh(p, w, v)
scale = maxval(abs(w))
if (scale > 0.0_dp) w = w/scale
cond = 1.0e6_dp*epsilon(1.0_dp)
pos = any(w > cond)
negv = any(w < -cond)
if (.not. pos .and. .not. negv) then
   out = constant(0.0_dp)
   allocate (cons(0))
   return
end if
if (pos .and. negv) call raise_error(cvf_value_error, &
   'quad_form canonicalization does not support indefinite matrices.')
allocate (m(n, count(abs(w) > cond)))
k = 0
do i = 1, n
   if ((pos .and. w(i) > cond) .or. (negv .and. w(i) < -cond)) then
      k = k + 1
      m(:, k) = v(:, i)*sqrt(abs(w(i)))
   end if
end do
a(1) = transpose(m) .mm. args(1)
a(2) = constant(1.0_dp)
call qol_cone_canon(id, a, t, cons)
if (pos) then
   out = scale*t
else
   out = (-scale)*t
end if
end subroutine qf_cone_canon

end module cvf_atoms_quad
