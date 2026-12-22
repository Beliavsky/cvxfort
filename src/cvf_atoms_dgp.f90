!> Atoms of disciplined geometric programming that are not DCP atoms: prod, cumprod,
!> pf_eigenvalue, eye_minus_inv (and resolvent), one_minus_pos (and diff_pos) and gmatmul.
!> Translated from cvxpy atoms/prod.py, cumprod.py, pf_eigenvalue.py, eye_minus_inv.py,
!> one_minus_pos.py and gmatmul.py.
!>
!> These atoms are neither convex nor concave (a DCP problem cannot use them except on
!> constants); their log-log curvature and their log-log canonicalizers are in cvf_dgp.
!> All arguments of these atoms are meant to be positive.
module cvf_atoms_dgp
use cvf_kinds, only: dp, raise_error, cvf_value_error
use cvf_expression
use cvf_atoms_affine, only: operator(*), operator(/), multiply, divide
use cvf_atoms_pwl, only: reduce_dim, reduce_shape
use cvf_linalg, only: inverse, eye
implicit none
private

public :: prod, cumprod, pf_eigenvalue, eye_minus_inv, resolvent, one_minus_pos, diff_pos, &
   gmatmul

integer, save :: k_prod = 0, k_cumprod = 0, k_pf = 0, k_emi = 0, k_omp = 0, k_gmatmul = 0

contains

recursive subroutine init_atoms()
if (k_prod > 0) return
k_prod = reg('prod', arg_nonneg, never2, arg_sign_nonneg, prod_numeric)
k_cumprod = reg('cumprod', arg_nonneg, never2, arg_sign_nonneg, cumprod_numeric)
k_pf = reg('pf_eigenvalue', always2, never2, nonneg_sign, pf_numeric)
k_emi = reg('eye_minus_inv', never2, never2, nonneg_sign, emi_numeric)
k_omp = reg('one_minus_pos', never2, always2, nonneg_sign, omp_numeric)
k_gmatmul = reg('gmatmul', gm_incr, gm_decr, nonneg_sign, gmatmul_numeric)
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

recursive logical function arg_nonneg(id, i)
integer, intent(in) :: id, i
arg_nonneg = is_nonneg_id(pool(id)%args(1))
if (.false.) arg_nonneg = i > 0
end function arg_nonneg

recursive subroutine nonneg_sign(id, nn, np)
integer, intent(in) :: id
logical, intent(out) :: nn, np
nn = .true.
np = .false.
if (.false.) nn = id > 0
end subroutine nonneg_sign

!> prod, cumprod: nonnegative if the argument is
recursive subroutine arg_sign_nonneg(id, nn, np)
integer, intent(in) :: id
logical, intent(out) :: nn, np
nn = is_nonneg_id(pool(id)%args(1))
np = .false.
end subroutine arg_sign_nonneg

!> gmatmul is increasing if A >= 0, decreasing if A <= 0
recursive logical function gm_incr(id, i)
integer, intent(in) :: id, i
gm_incr = all(pool(id)%rpar >= 0.0_dp)
if (.false.) gm_incr = i > 0
end function gm_incr

recursive logical function gm_decr(id, i)
integer, intent(in) :: id, i
gm_decr = all(pool(id)%rpar <= 0.0_dp)
if (.false.) gm_decr = i > 0
end function gm_decr

! ================================ constructors ===========================================

!> product of the entries of x, or along dim (1: of each column, 2: of each row); log-log
!> affine, neither convex nor concave (cvxpy's prod)
recursive type(expr) function prod(x, dim, keepdims) result(e)
type(expr), intent(in) :: x
integer, intent(in), optional :: dim
logical, intent(in), optional :: keepdims
integer :: d, m, n
logical :: keep
call init_atoms()
keep = .false.
if (present(keepdims)) keep = keepdims
d = reduce_dim(x, dim)
call reduce_shape(nrows(x), ncols(x), d, keep, m, n)
e%id = new_node(k_prod, m, n, args=[x%id], ipar=[d, merge(1, 0, keep)])
end function prod

!> cumulative product along dim (1, the default: down the columns, cvxpy's axis=0; 2: along
!> the rows); log-log affine
recursive type(expr) function cumprod(x, dim) result(e)
type(expr), intent(in) :: x
integer, intent(in), optional :: dim
integer :: d
call init_atoms()
d = 1
if (present(dim)) d = dim
if (d /= 1 .and. d /= 2) call raise_error(cvf_value_error, 'cumprod: dim must be 1 or 2')
e%id = new_node(k_cumprod, nrows(x), ncols(x), args=[x%id], ipar=[d])
end function cumprod

!> Perron-Frobenius eigenvalue (spectral radius) of an elementwise positive square matrix;
!> log-log convex
recursive type(expr) function pf_eigenvalue(x) result(e)
type(expr), intent(in) :: x
call init_atoms()
if (nrows(x) /= ncols(x)) call raise_error(cvf_value_error, &
   'The argument to pf_eigenvalue must be a 2-d square array.')
e%id = new_node(k_pf, 1, 1, args=[x%id])
end function pf_eigenvalue

!> (I - X)^(-1) for an elementwise positive square matrix X of spectral radius below 1;
!> log-log convex
recursive type(expr) function eye_minus_inv(x) result(e)
type(expr), intent(in) :: x
call init_atoms()
if (nrows(x) /= ncols(x)) call raise_error(cvf_value_error, &
   'The argument to `eye_minus_inv` must be a square matrix.')
e%id = new_node(k_emi, nrows(x), ncols(x), args=[x%id])
end function eye_minus_inv

!> the resolvent (sI - X)^(-1) = 1/s eye_minus_inv(X/s) of a positive matrix, s > 0
recursive type(expr) function resolvent(x, s) result(e)
type(expr), intent(in) :: x
real(kind=dp), intent(in) :: s
e = (1.0_dp/s)*eye_minus_inv(x/s)
end function resolvent

!> 1 - x on the domain 0 < x < 1, elementwise; log-log concave
recursive type(expr) function one_minus_pos(x) result(e)
type(expr), intent(in) :: x
call init_atoms()
e%id = new_node(k_omp, nrows(x), ncols(x), args=[x%id])
end function one_minus_pos

!> x - y on the domain x > y > 0: x * one_minus_pos(y/x); log-log concave
recursive type(expr) function diff_pos(x, y) result(e)
type(expr), intent(in) :: x, y
e = multiply(x, one_minus_pos(divide(y, x)))
end function diff_pos

!> geometric matrix product A <> X: entry (i, j) is prod_k X(k, j)^A(i, k), for a constant A
!> and a positive X; log-log affine
recursive type(expr) function gmatmul(a, x) result(e)
real(kind=dp), intent(in) :: a(:, :)
type(expr), intent(in) :: x
call init_atoms()
if (size(a, 2) /= nrows(x)) call raise_error(cvf_value_error, &
   'gmatmul: incompatible dimensions')
if (.not. is_pos_leafy(x%id)) call raise_error(cvf_value_error, &
   'gmatmul(A, X) requires that X be positive.')
e%id = new_node(k_gmatmul, size(a, 1), ncols(x), args=[x%id], &
   ipar=[size(a, 1), size(a, 2)], rpar=reshape(a, [size(a)]))
end function gmatmul

!> cvxpy's is_pos for the argument of gmatmul: positive leaves and positive constants;
!> other expressions are accepted when they are nonnegative
recursive logical function is_pos_leafy(id) result(res)
integer, intent(in) :: id
select case (pool(id)%kind)
case (k_variable, k_parameter)
   res = pool(id)%pos
case (k_constant)
   res = all(constant_data(id) > 0.0_dp)
case default
   res = is_nonneg_id(id)
end select
end function is_pos_leafy

! ================================ numeric values =========================================

recursive function prod_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
real(kind=dp), allocatable :: r(:)
integer :: j
associate (a => vals(1)%a)
   select case (pool(id)%ipar(1))
   case (0)
      r = [product(a)]
   case (1)
      allocate (r(size(a, 2)))
      do j = 1, size(a, 2)
         r(j) = product(a(:, j))
      end do
   case default
      allocate (r(size(a, 1)))
      do j = 1, size(a, 1)
         r(j) = product(a(j, :))
      end do
   end select
end associate
v = reshape(r, [pool(id)%rows, pool(id)%cols])
end function prod_numeric

recursive function cumprod_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
integer :: i
v = vals(1)%a
if (pool(id)%ipar(1) == 1) then
   do i = 2, size(v, 1)
      v(i, :) = v(i, :)*v(i - 1, :)
   end do
else
   do i = 2, size(v, 2)
      v(:, i) = v(:, i)*v(:, i - 1)
   end do
end if
end function cumprod_numeric

!> spectral radius of a nonnegative matrix by power iteration on X + I (whose dominant
!> eigenvalue rho(X) + 1 is strictly dominant)
recursive function pf_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
real(kind=dp), allocatable :: a(:, :), x(:), y(:)
real(kind=dp) :: lam, lam_old
integer :: n, it, i
a = vals(1)%a
n = size(a, 1)
allocate (v(1, 1))
if (any(a /= a)) then
   v = a(1, 1)
   return
end if
a = abs(a)
do i = 1, n
   a(i, i) = a(i, i) + 1.0_dp
end do
allocate (x(n))
x = 1.0_dp/sqrt(real(n, dp))
lam_old = 0.0_dp
lam = 0.0_dp
do it = 1, 100000
   y = matmul(a, x)
   lam = norm2(y)
   if (lam == 0.0_dp) exit
   x = y/lam
   if (abs(lam - lam_old) <= 1.0e-15_dp*lam .and. it > 2) exit
   lam_old = lam
end do
v(1, 1) = lam - 1.0_dp
if (.false.) v(1, 1) = v(1, 1) + id
end function pf_numeric

recursive function emi_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
integer :: n
n = pool(id)%rows
if (any(vals(1)%a /= vals(1)%a)) then
   v = vals(1)%a
   return
end if
v = inverse(eye(n) - vals(1)%a)
end function emi_numeric

recursive function omp_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
v = 1.0_dp - vals(1)%a
if (.false.) v = v + id
end function omp_numeric

recursive function gmatmul_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
real(kind=dp), allocatable :: a(:, :)
a = reshape(pool(id)%rpar, pool(id)%ipar(1:2))
v = exp(matmul(a, log(vals(1)%a)))
end function gmatmul_numeric

end module cvf_atoms_dgp
