!> Quasiconvex and quasiconcave atoms of disciplined quasiconvex programming: ceil, floor,
!> sign, length, dist_ratio, gen_lambda_max and condition_number.  Translated from cvxpy
!> atoms/elementwise/ceil.py, sign.py, length.py, dist_ratio.py, gen_lambda_max.py and
!> condition_number.py.
!>
!> These atoms are neither convex nor concave; their quasiconvexity rules, sublevel and
!> superlevel sets and inverses are in cvf_dqcp.
module cvf_atoms_dqcp
use cvf_kinds, only: dp, raise_error, cvf_value_error
use cvf_expression
use cvf_linalg, only: eigh, cholesky, inverse
implicit none
private

public :: ceil, floor, sign, length, dist_ratio, gen_lambda_max, condition_number

!> cvxpy's ATOM_EVAL_TOL (settings.py)
real(kind=dp), parameter, public :: atom_eval_tol = 1.0e-4_dp

integer, save :: k_ceil = 0, k_floor = 0, k_sign = 0, k_length = 0, k_dist_ratio = 0, &
   k_gen_lambda_max = 0, k_condition_number = 0

interface dist_ratio
   module procedure dist_ratio_ee, dist_ratio_er1
end interface dist_ratio

!> generic, so that the intrinsics floor and sign stay available for reals
interface floor
   module procedure floor_e
end interface floor

interface sign
   module procedure sign_e
end interface sign

interface gen_lambda_max
   module procedure gen_lambda_max_ee
end interface gen_lambda_max

contains

recursive subroutine init_atoms()
if (k_ceil > 0) return
k_ceil = reg('ceil', always2, never2, arg_sign, ceil_numeric)
k_floor = reg('floor', always2, never2, arg_sign, floor_numeric)
k_sign = reg('sign', never2, never2, arg_sign, sign_numeric)
k_length = reg('length', length_incr, length_decr, nonneg_sign, length_numeric)
k_dist_ratio = reg('dist_ratio', never2, never2, nonneg_sign, dist_ratio_numeric)
k_gen_lambda_max = reg('gen_lambda_max', never2, never2, unknown_sign, glm_numeric)
k_condition_number = reg('condition_number', never2, never2, nonneg_sign, cond_numeric)
end subroutine init_atoms

!> register an atom that is neither convex nor concave
recursive integer function reg(name, incr, decr, sgn, numeric) result(k)
character(len=*), intent(in) :: name
procedure(node_arg_pred) :: incr, decr
procedure(node_sign) :: sgn
procedure(node_numeric) :: numeric
type(atom_rules) :: r
r = atom_rules()
r%name = name
r%atom_convex => never
r%atom_concave => never
r%incr => incr
r%decr => decr
r%sign => sgn
r%numeric => numeric
k = register_atom(r)
end function reg

! ================================ rules ==================================================

recursive logical function never(id)
integer, intent(in) :: id
never = .false.
if (.false.) never = id > 0
end function never

recursive logical function always2(id, i)
integer, intent(in) :: id, i
always2 = .true.
if (.false.) always2 = id + i > 0
end function always2

recursive logical function never2(id, i)
integer, intent(in) :: id, i
never2 = .false.
if (.false.) never2 = id + i > 0
end function never2

recursive logical function length_incr(id, i)
integer, intent(in) :: id, i
length_incr = is_nonneg_id(pool(id)%args(i))
end function length_incr

recursive logical function length_decr(id, i)
integer, intent(in) :: id, i
length_decr = is_nonpos_id(pool(id)%args(i))
end function length_decr

!> the sign of the argument (ceil, floor, sign)
recursive subroutine arg_sign(id, nn, np)
integer, intent(in) :: id
logical, intent(out) :: nn, np
nn = is_nonneg_id(pool(id)%args(1))
np = is_nonpos_id(pool(id)%args(1))
end subroutine arg_sign

recursive subroutine nonneg_sign(id, nn, np)
integer, intent(in) :: id
logical, intent(out) :: nn, np
nn = .true.
np = .false.
if (.false.) nn = id > 0
end subroutine nonneg_sign

recursive subroutine unknown_sign(id, nn, np)
integer, intent(in) :: id
logical, intent(out) :: nn, np
nn = .false.
np = .false.
if (.false.) nn = id > 0
end subroutine unknown_sign

! ================================ constructors ===========================================

!> elementwise ceiling (quasilinear, increasing)
recursive type(expr) function ceil(x) result(e)
type(expr), intent(in) :: x
call init_atoms()
e%id = new_node(k_ceil, nrows(x), ncols(x), args=[x%id])
end function ceil

!> elementwise floor (quasilinear, increasing)
recursive type(expr) function floor_e(x) result(e)
type(expr), intent(in) :: x
call init_atoms()
e%id = new_node(k_floor, nrows(x), ncols(x), args=[x%id])
end function floor_e

!> sign: 1 where x > 0, -1 where x <= 0 (quasilinear for a scalar x)
recursive type(expr) function sign_e(x) result(e)
type(expr), intent(in) :: x
call init_atoms()
e%id = new_node(k_sign, nrows(x), ncols(x), args=[x%id])
end function sign_e

!> length of a vector: the index of its last nonzero entry (quasiconvex)
recursive type(expr) function length(x) result(e)
type(expr), intent(in) :: x
call init_atoms()
if (nrows(x) /= 1 .and. ncols(x) /= 1) &
   call raise_error(cvf_value_error, '`length` can only be applied to vectors.')
e%id = new_node(k_length, 1, 1, args=[x%id])
end function length

!> ||x - a||_2 / ||x - b||_2 for constants a and b (quasiconvex on ||x - a|| <= ||x - b||)
recursive type(expr) function dist_ratio_ee(x, a, b) result(e)
type(expr), intent(in) :: x, a, b
call init_atoms()
if (.not. is_constant_id(a%id)) call raise_error(cvf_value_error, '`a` must be a constant.')
if (.not. is_constant_id(b%id)) call raise_error(cvf_value_error, '`b` must be a constant.')
e%id = new_node(k_dist_ratio, 1, 1, args=[x%id, a%id, b%id])
end function dist_ratio_ee

recursive type(expr) function dist_ratio_er1(x, a, b) result(e)
type(expr), intent(in) :: x
real(kind=dp), intent(in) :: a(:), b(:)
e = dist_ratio_ee(x, constant(a), constant(b))
end function dist_ratio_er1

!> the largest generalized eigenvalue: max lambda with A v = lambda B v, A symmetric and B
!> positive definite (quasiconvex)
recursive type(expr) function gen_lambda_max_ee(a, b) result(e)
type(expr), intent(in) :: a, b
call init_atoms()
if (nrows(a) /= ncols(a) .or. nrows(b) /= ncols(b) .or. nrows(a) /= nrows(b)) &
   call raise_error(cvf_value_error, 'The arguments to gen_lambda_max must be square '// &
   'and have the same dimensions.')
e%id = new_node(k_gen_lambda_max, 1, 1, args=[a%id, b%id])
end function gen_lambda_max_ee

!> condition number lambda_max(A) / lambda_min(A) of a positive definite matrix
!> (quasiconvex)
recursive type(expr) function condition_number(a) result(e)
type(expr), intent(in) :: a
call init_atoms()
if (nrows(a) /= ncols(a)) call raise_error(cvf_value_error, &
   'The argument to condition_number must be a 2-d square array')
e%id = new_node(k_condition_number, 1, 1, args=[a%id])
end function condition_number

! ================================ numeric values =========================================

!> cvxpy's ceil numeric: ceil(around(x, 4)) (4 = -log10(ATOM_EVAL_TOL))
recursive function ceil_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
v = real(ceiling(round4(vals(1)%a)), dp)
if (.false.) v = v + id
end function ceil_numeric

recursive function floor_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
v = real(floor(round4(vals(1)%a)), dp)
if (.false.) v = v + id
end function floor_numeric

!> numpy's around(x, 4) (with NaN and infinities kept)
recursive elemental real(kind=dp) function round4(x) result(r)
real(kind=dp), intent(in) :: x
if (x /= x .or. abs(x) > 1.0e15_dp) then
   r = x
else
   r = anint(x*1.0e4_dp)/1.0e4_dp
end if
end function round4

recursive function sign_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
v = merge(1.0_dp, -1.0_dp, vals(1)%a > 0.0_dp)
if (.false.) v = v + id
end function sign_numeric

recursive function length_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
real(kind=dp), allocatable :: x(:)
integer :: i
x = vecf(vals(1)%a)
allocate (v(1, 1))
v = 0.0_dp
do i = size(x), 1, -1
   if (abs(x(i)) > atom_eval_tol) then
      v = real(i, dp)
      exit
   end if
end do
if (any(x /= x)) v = x(1)
if (.false.) v = v + id
end function length_numeric

recursive function dist_ratio_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
allocate (v(1, 1))
v = norm2(vals(1)%a - vals(2)%a)/norm2(vals(1)%a - vals(3)%a)
if (.false.) v = v + id
end function dist_ratio_numeric

!> largest eigenvalue of L^-1 A L^-T, B = L L^T
recursive function glm_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
real(kind=dp), allocatable :: l(:, :), li(:, :), c(:, :), w(:), z(:, :)
integer :: n
logical :: ok
n = size(vals(1)%a, 1)
allocate (v(1, 1), l(n, n), w(n), z(n, n))
if (any(vals(1)%a /= vals(1)%a) .or. any(vals(2)%a /= vals(2)%a)) then
   v = vals(1)%a(1, 1) + vals(2)%a(1, 1)
   return
end if
call cholesky(vals(2)%a, l, ok)
if (.not. ok) call raise_error(cvf_value_error, 'gen_lambda_max: B is not positive definite')
li = inverse(l)
c = matmul(li, matmul(vals(1)%a, transpose(li)))
call eigh(c, w, z)
v = w(n)
if (.false.) v = v + id
end function glm_numeric

recursive function cond_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
real(kind=dp), allocatable :: w(:), z(:, :)
integer :: n
n = size(vals(1)%a, 1)
allocate (v(1, 1), w(n), z(n, n))
if (any(vals(1)%a /= vals(1)%a)) then
   v = vals(1)%a(1, 1)
   return
end if
call eigh(vals(1)%a, w, z)
v = w(n)/w(1)
if (.false.) v = v + id
end function cond_numeric

end module cvf_atoms_dqcp
