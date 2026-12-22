!> Spectral and matrix atoms whose canonicalizations use the positive semidefinite cone:
!> lambda_max, lambda_min, lambda_sum_largest, lambda_sum_smallest, sigma_max, norm_nuc,
!> log_det, matrix_frac, tr_inv, von_neumann_entr, quantum_rel_entr and quantum_cond_entr
!> (cvxpy's quadrature approximations), and the affine partial_trace.  Translated from cvxpy
!> atoms/{lambda_max,lambda_min,lambda_sum_largest,lambda_sum_smallest,sigma_max,norm_nuc,
!> log_det,matrix_frac,tr_inv,von_neumann_entr,quantum_rel_entr,quantum_cond_entr}.py,
!> atoms/affine/partial_trace.py, reductions/dcp2cone/canonicalizers/{lambda_max,
!> lambda_sum_largest,sigma_max,normNuc,log_det,matrix_frac,tr_inv,von_neumann_entr,
!> quantum_rel_entr}_canon.py and reductions/cone2cone/approx.py (gauss_legendre,
!> rotated_quad_cone, RelEntrConeQuad_canon, OpRelEntrConeQuad_canon,
!> von_neumann_entr_QuadApprox).
!>
!> Some canonicalizers add a symmetry constraint when the argument is not known to be
!> symmetric; sym_expr reproduces cvxpy's is_symmetric rules for that decision (symmetric
!> leaves and constants, sums, scalar multiples, negation, transpose, diag of a vector), so
!> that the constraints are the same as cvxpy's.
!>
!> DPP: no canonicalizer reads the value of an argument, and no rule requires a constant
!> argument (MatrixFrac's is_quadratic / has_quadratic_term test is_constant_id, which is
!> false for parameters in the DPP scope), so parameter-affine arguments are allowed.
module cvf_atoms_psd
use cvf_kinds, only: dp, nan, pos_inf, neg_inf, raise_error, cvf_value_error
use cvf_sparse, only: csc_matrix, csc_from_dense
use cvf_linalg, only: eigh, cholesky, solve, eye_m => eye
use cvf_expression
use cvf_atoms_affine
use cvf_constraint
use cvf_canon, only: register_canon
use cvf_atoms_quad, only: quad_form
implicit none
private

public :: lambda_max, lambda_min, lambda_sum_largest, lambda_sum_smallest, sigma_max, &
   norm_nuc, log_det, matrix_frac, tr_inv, von_neumann_entr, quantum_rel_entr, &
   quantum_cond_entr, partial_trace, sym_expr, gauss_legendre

integer, save :: k_lmax = 0, k_lsl = 0, k_smax = 0, k_nuc = 0, k_logdet = 0, k_mfrac = 0, &
   k_trinv = 0, k_vne = 0, k_qre = 0

interface lambda_sum_largest
   module procedure lsl_r, lsl_i
end interface
interface lambda_sum_smallest
   module procedure lss_r, lss_i
end interface
interface matrix_frac
   module procedure matrix_frac_ee, matrix_frac_er2
end interface

contains

recursive subroutine init_atoms()
if (k_lmax > 0) return
k_lmax = reg('lambda_max', always, never, s_unknown, lmax_numeric)
call register_canon(k_lmax, cone=lmax_canon)
k_lsl = reg('lambda_sum_largest', always, never, s_unknown, lsl_numeric)
call register_canon(k_lsl, cone=lsl_canon)
k_smax = reg('sigma_max', always, never, s_nonneg, smax_numeric)
call register_canon(k_smax, cone=smax_canon)
k_nuc = reg('normNuc', always, never, s_nonneg, nuc_numeric)
call register_canon(k_nuc, cone=nuc_canon)
k_logdet = reg('log_det', never, always, s_unknown, logdet_numeric)
call register_canon(k_logdet, cone=logdet_canon)
k_mfrac = reg('MatrixFrac', always, never, s_nonneg, mfrac_numeric, mfrac_quadratic, &
   mfrac_quad_term)
call register_canon(k_mfrac, cone=mfrac_canon)
k_trinv = reg('tr_inv', always, never, s_nonneg, trinv_numeric)
call register_canon(k_trinv, cone=trinv_canon)
k_vne = reg('von_neumann_entr', never, always, s_unknown, vne_numeric)
call register_canon(k_vne, cone=vne_canon)
k_qre = reg('quantum_rel_entr', always, never, s_unknown, qre_numeric)
call register_canon(k_qre, cone=qre_canon)
end subroutine init_atoms

!> register an atom that is not monotone in its arguments
recursive integer function reg(name, cvx, ccv, sgn, numeric, quadratic, quad_term) result(k)
character(len=*), intent(in) :: name
procedure(node_pred) :: cvx, ccv
procedure(node_sign) :: sgn
procedure(node_numeric) :: numeric
procedure(node_pred), optional :: quadratic, quad_term
type(atom_rules) :: r
r = atom_rules()
r%name = name
r%atom_convex => cvx
r%atom_concave => ccv
r%incr => never2
r%decr => never2
r%sign => sgn
r%numeric => numeric
if (present(quadratic)) r%quadratic => quadratic
if (present(quad_term)) r%quad_term => quad_term
k = register_atom(r)
end function reg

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

recursive logical function never2(id, i)
integer, intent(in) :: id, i
never2 = .false.
if (.false.) never2 = id + i > 0
end function never2

recursive subroutine s_nonneg(id, nn, np)
integer, intent(in) :: id
logical, intent(out) :: nn, np
nn = .true.
np = .false.
if (.false.) nn = id > 0
end subroutine s_nonneg

recursive subroutine s_unknown(id, nn, np)
integer, intent(in) :: id
logical, intent(out) :: nn, np
nn = .false.
np = .false.
if (.false.) nn = id > 0
end subroutine s_unknown

! ================================ helpers ================================================

!> cvxpy's Expression.is_symmetric for the expression tree of node id
recursive logical function sym_expr(id) result(res)
integer, intent(in) :: id
integer :: i, k
integer, allocatable :: a(:)
res = .false.
if (pool(id)%rows /= pool(id)%cols) return
res = .true.
if (pool(id)%rows == 1) return
k = pool(id)%kind
select case (k)
case (k_variable, k_constant)
   res = is_symmetric_id(id)
case (k_add, k_multiply)
   a = pool(id)%args
   do i = 1, size(a)
      if (.not. sym_expr(a(i))) then
         res = .false.
         return
      end if
   end do
case (k_neg, k_transpose)
   res = sym_expr(pool(id)%args(1))
case (k_diag_vec)
   res = pool(id)%ipar(1) == 0
case (k_promote)
   res = .true.
case (k_linmap)
   ! cvxpy's symmetric_wrap (cvf_complex marks it with ipar = [1])
   res = .false.
   if (allocated(pool(id)%ipar)) res = pool(id)%ipar(1) == 1
case default
   res = .false.
end select
end function sym_expr

!> constant identity matrix
recursive type(expr) function eye_c(n) result(e)
integer, intent(in) :: n
e = constant(eye_m(n))
end function eye_c

!> symmetric part of a square matrix
recursive function symm(a) result(s)
real(kind=dp), intent(in) :: a(:, :)
real(kind=dp), allocatable :: s(:, :)
s = 0.5_dp*(a + transpose(a))
end function symm

!> eigenvalues (ascending) of the symmetric part
recursive function eigvals(a) result(w)
real(kind=dp), intent(in) :: a(:, :)
real(kind=dp), allocatable :: w(:)
real(kind=dp), allocatable :: v(:, :)
allocate (w(size(a, 1)), v(size(a, 1), size(a, 1)))
call eigh(symm(a), w, v)
end function eigvals

!> nodes and weights of the n-point Gauss-Legendre quadrature on [0, 1] (cvxpy's
!> gauss_legendre of reductions/cone2cone/approx.py)
recursive subroutine gauss_legendre(n, w, x)
integer, intent(in) :: n
real(kind=dp), allocatable, intent(out) :: w(:), x(:)
real(kind=dp), allocatable :: t(:, :), v(:, :)
real(kind=dp) :: beta
integer :: i
allocate (t(n, n), v(n, n), w(n), x(n))
t = 0.0_dp
do i = 1, n - 1
   beta = 0.5_dp/sqrt(1.0_dp - (2.0_dp*i)**(-2))
   t(i, i + 1) = beta
   t(i + 1, i) = beta
end do
call eigh(t, x, v)
w = 2.0_dp*v(1, :)**2
x = (x + 1.0_dp)/2.0_dp
w = w/2.0_dp
end subroutine gauss_legendre

!> lambda_max_canon: t with PSD(t I - A), and upper_tri(A) == upper_tri(A') if A is not
!> known to be symmetric
recursive subroutine lmax_core(a, t, cons)
type(expr), intent(in) :: a
type(expr), intent(out) :: t
type(constraint), allocatable, intent(out) :: cons(:)
integer :: n
n = nrows(a)
t = variable(1, 1)
cons = [psd(t*eye_c(n) - a)]
if (.not. sym_expr(a%id)) cons = [cons, upper_tri(a) == upper_tri(transpose(a))]
end subroutine lmax_core

recursive subroutine check_square(a, name)
type(expr), intent(in) :: a
character(len=*), intent(in) :: name
if (nrows(a) /= ncols(a)) call raise_error(cvf_value_error, &
   'The argument to '//name//' must resolve to a square matrix.')
end subroutine check_square

! ================================ constructors ===========================================

!> largest eigenvalue of a symmetric matrix (convex)
recursive type(expr) function lambda_max(a) result(e)
type(expr), intent(in) :: a
call init_atoms()
call check_square(a, 'lambda_max')
e%id = new_node(k_lmax, 1, 1, args=[a%id])
end function lambda_max

!> smallest eigenvalue, -lambda_max(-a) (concave)
recursive type(expr) function lambda_min(a) result(e)
type(expr), intent(in) :: a
e = -lambda_max(-a)
end function lambda_min

!> sum of the k largest eigenvalues (k > 0 may be fractional) (convex)
recursive type(expr) function lsl_r(a, k) result(e)
type(expr), intent(in) :: a
real(kind=dp), intent(in) :: k
call init_atoms()
call check_square(a, 'lambda_sum_largest')
if (k <= 0.0_dp) call raise_error(cvf_value_error, 'Second argument must be a positive number.')
e%id = new_node(k_lsl, 1, 1, args=[a%id], rpar=[k])
end function lsl_r

recursive type(expr) function lsl_i(a, k) result(e)
type(expr), intent(in) :: a
integer, intent(in) :: k
e = lsl_r(a, real(k, dp))
end function lsl_i

!> sum of the k smallest eigenvalues, -lambda_sum_largest(-a, k) (concave)
recursive type(expr) function lss_r(a, k) result(e)
type(expr), intent(in) :: a
real(kind=dp), intent(in) :: k
e = -lsl_r(-a, k)
end function lss_r

recursive type(expr) function lss_i(a, k) result(e)
type(expr), intent(in) :: a
integer, intent(in) :: k
e = -lsl_r(-a, real(k, dp))
end function lss_i

!> largest singular value (convex)
recursive type(expr) function sigma_max(a) result(e)
type(expr), intent(in) :: a
call init_atoms()
e%id = new_node(k_smax, 1, 1, args=[a%id])
end function sigma_max

!> nuclear norm, the sum of the singular values (cvxpy's normNuc) (convex)
recursive type(expr) function norm_nuc(a) result(e)
type(expr), intent(in) :: a
call init_atoms()
e%id = new_node(k_nuc, 1, 1, args=[a%id])
end function norm_nuc

!> log det(a) of a symmetric positive definite matrix (concave)
recursive type(expr) function log_det(a) result(e)
type(expr), intent(in) :: a
call init_atoms()
if (nrows(a) /= ncols(a)) call raise_error(cvf_value_error, &
   'The argument to log_det must be a 2-d square array.')
e%id = new_node(k_logdet, 1, 1, args=[a%id])
end function log_det

!> trace(x' p^-1 x) for an (n x m) matrix or n-vector x and a positive definite p (convex)
recursive type(expr) function matrix_frac_ee(x, p) result(e)
type(expr), intent(in) :: x, p
call init_atoms()
if (nrows(p) /= ncols(p)) call raise_error(cvf_value_error, &
   'The second argument to matrix_frac must be a square matrix.')
if (nrows(x) /= nrows(p)) call raise_error(cvf_value_error, &
   'The arguments to matrix_frac have incompatible dimensions.')
e%id = new_node(k_mfrac, 1, 1, args=[x%id, p%id])
end function matrix_frac_ee

!> matrix_frac with a numeric p: quad_form(x, (inv(p) + inv(p)')/2) for a vector x (as
!> cvxpy), MatrixFrac with the constant p otherwise
recursive type(expr) function matrix_frac_er2(x, p) result(e)
type(expr), intent(in) :: x
real(kind=dp), intent(in) :: p(:, :)
real(kind=dp), allocatable :: pinv(:, :)
if (ncols(x) == 1 .and. size(p, 1) == size(p, 2) .and. size(p, 1) == nrows(x)) then
   pinv = solve(p, eye_m(size(p, 1)))
   e = quad_form(x, (pinv + transpose(pinv))/2.0_dp)
else
   e = matrix_frac_ee(x, constant(p))
end if
end function matrix_frac_er2

!> trace of the inverse of a symmetric positive definite matrix (convex)
recursive type(expr) function tr_inv(a) result(e)
type(expr), intent(in) :: a
call init_atoms()
if (nrows(a) /= ncols(a)) call raise_error(cvf_value_error, &
   'The argument to tr_inv must be a 2-d square array.')
e%id = new_node(k_trinv, 1, 1, args=[a%id])
end function tr_inv

!> von Neumann entropy -trace(a log a) of a symmetric psd matrix (concave); with
!> quad_approx = [m, k] the exponential cone of the canonicalization is replaced by cvxpy's
!> quadrature approximation with second-order cones
recursive type(expr) function von_neumann_entr(a, quad_approx) result(e)
type(expr), intent(in) :: a
integer, intent(in), optional :: quad_approx(2)
integer :: qa(2)
call init_atoms()
call check_square(a, 'von_neumann_entr')
if (.not. sym_expr(a%id)) call raise_error(cvf_value_error, &
   'The argument to von_neumann_entr must be a Hermitian matrix.')
qa = 0
if (present(quad_approx)) qa = quad_approx
e%id = new_node(k_vne, 1, 1, args=[a%id], ipar=qa)
end function von_neumann_entr

!> quantum relative entropy trace(x (log x - log y)) of symmetric psd matrices (convex),
!> approximated by cvxpy's quadrature with quad_approx = [m, k] (default [3, 3])
recursive type(expr) function quantum_rel_entr(x, y, quad_approx) result(e)
type(expr), intent(in) :: x, y
integer, intent(in), optional :: quad_approx(2)
if (.not. (sym_expr(x%id) .and. sym_expr(y%id))) call raise_error(cvf_value_error, &
   'The arguments to quantum_rel_entr must both be hermitian.')
e = qre_node(x, y, quad_approx)
end function quantum_rel_entr

recursive type(expr) function qre_node(x, y, quad_approx) result(e)
type(expr), intent(in) :: x, y
integer, intent(in), optional :: quad_approx(2)
integer :: qa(2)
call init_atoms()
if (nrows(x) /= ncols(x) .or. nrows(y) /= ncols(y) .or. nrows(x) /= nrows(y)) &
   call raise_error(cvf_value_error, 'quantum_rel_entr: arguments must be square, same order')
qa = [3, 3]
if (present(quad_approx)) qa = quad_approx
e%id = new_node(k_qre, 1, 1, args=[x%id, y%id], ipar=qa)
end function qre_node

!> quantum conditional entropy of a bipartite state rho of order dims(1) dims(2),
!> conditioning on subsystem sys (0, the default, or 1, as in cvxpy):
!> -quantum_rel_entr(rho, kron(I, partial_trace(rho, dims, 0))) for sys = 0 (concave)
recursive type(expr) function quantum_cond_entr(rho, dims, sys, quad_approx) result(e)
type(expr), intent(in) :: rho
integer, intent(in) :: dims(2)
integer, intent(in), optional :: sys
integer, intent(in), optional :: quad_approx(2)
integer :: s
type(expr) :: comp
s = 0
if (present(sys)) s = sys
if (.not. sym_expr(rho%id)) call raise_error(cvf_value_error, &
   'The arguments to quantum_rel_entr must both be hermitian.')
if (s == 0) then
   comp = kron(eye_m(dims(1)), partial_trace(rho, dims, 0))
else if (s == 1) then
   comp = kron(partial_trace(rho, dims, 1), eye_m(dims(2)))
else
   call raise_error(cvf_value_error, 'Argument sys must be either 0 or 1.')
end if
! the composite argument is symmetric by construction (cvxpy's hermitian_wrap)
e = -qre_node(rho, comp, quad_approx)
end function quantum_cond_entr

!> partial trace of a square matrix over subsystem axis (0-based, as in cvxpy) of the tensor
!> product with subsystem dimensions dims: sum_j (I x <j| x I) a (I x |j> x I)
recursive type(expr) function partial_trace(a, dims, axis) result(e)
type(expr), intent(in) :: a
integer, intent(in) :: dims(:)
integer, intent(in), optional :: axis
real(kind=dp), allocatable :: aj(:, :), m(:, :), v(:, :)
integer :: ax, j, i, n, nout
ax = 0
if (present(axis)) ax = axis
if (ax < 0 .or. ax >= size(dims)) call raise_error(cvf_value_error, &
   'partial_trace: invalid axis')
n = product(dims)
if (nrows(a) /= n .or. ncols(a) /= n) call raise_error(cvf_value_error, &
   'partial_trace: the dimensions do not match the shape of the argument')
nout = n/dims(ax + 1)
allocate (m(nout*nout, n*n))
m = 0.0_dp
do j = 1, dims(ax + 1)
   aj = reshape([1.0_dp], [1, 1])
   do i = 1, size(dims)
      if (i == ax + 1) then
         allocate (v(1, dims(i)))
         v = 0.0_dp
         v(1, j) = 1.0_dp
      else
         v = eye_m(dims(i))
      end if
      aj = kron_r(aj, v)
      deallocate (v)
   end do
   ! vec(aj X aj') = (aj kron aj) vec(X)
   m = m + kron_r(aj, aj)
end do
e = linear_map(a, csc_from_dense(m), nout, nout)
contains
   recursive function kron_r(p, q) result(r)
   real(kind=dp), intent(in) :: p(:, :), q(:, :)
   real(kind=dp), allocatable :: r(:, :)
   integer :: ii, jj, mq, nq
   mq = size(q, 1)
   nq = size(q, 2)
   allocate (r(size(p, 1)*mq, size(p, 2)*nq))
   do jj = 1, size(p, 2)
      do ii = 1, size(p, 1)
         r((ii - 1)*mq + 1:ii*mq, (jj - 1)*nq + 1:jj*nq) = p(ii, jj)*q
      end do
   end do
   end function kron_r
end function partial_trace

! ================================ numeric values =========================================

recursive function lmax_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
real(kind=dp), allocatable :: w(:)
w = eigvals(vals(1)%a)
allocate (v(1, 1))
v(1, 1) = w(size(w))
if (.false.) v = id
end function lmax_numeric

recursive function lsl_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
real(kind=dp), allocatable :: w(:)
real(kind=dp) :: k, kfrac
integer :: kf, n
w = eigvals(vals(1)%a)
n = size(w)
k = pool(id)%rpar(1)
kf = floor(k)
kfrac = k - kf
allocate (v(1, 1))
v(1, 1) = 0.0_dp
if (kf > 0) v(1, 1) = sum(w(max(1, n - kf + 1):n))
if (kfrac > 0.0_dp .and. kf < n) v(1, 1) = v(1, 1) + kfrac*w(n - kf)
end function lsl_numeric

recursive function smax_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
real(kind=dp), allocatable :: w(:)
w = eigvals(matmul(transpose(vals(1)%a), vals(1)%a))
allocate (v(1, 1))
v(1, 1) = sqrt(max(w(size(w)), 0.0_dp))
if (.false.) v = id
end function smax_numeric

recursive function nuc_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
real(kind=dp), allocatable :: w(:)
if (size(vals(1)%a, 1) >= size(vals(1)%a, 2)) then
   w = eigvals(matmul(transpose(vals(1)%a), vals(1)%a))
else
   w = eigvals(matmul(vals(1)%a, transpose(vals(1)%a)))
end if
allocate (v(1, 1))
v(1, 1) = sum(sqrt(max(w, 0.0_dp)))
if (.false.) v = id
end function nuc_numeric

recursive function logdet_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
real(kind=dp), allocatable :: l(:, :)
logical :: ok
integer :: i
allocate (v(1, 1), l(size(vals(1)%a, 1), size(vals(1)%a, 1)))
call cholesky(symm(vals(1)%a), l, ok)
if (.not. ok) then
   v(1, 1) = neg_inf()
else
   v(1, 1) = 2.0_dp*sum([(log(l(i, i)), i=1, size(l, 1))])
end if
if (.false.) v = id
end function logdet_numeric

recursive function mfrac_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
real(kind=dp), allocatable :: y(:, :)
integer :: j
y = solve(vals(2)%a, vals(1)%a)
allocate (v(1, 1))
v(1, 1) = 0.0_dp
do j = 1, size(y, 2)
   v(1, 1) = v(1, 1) + dot_product(vals(1)%a(:, j), y(:, j))
end do
if (.false.) v = id
end function mfrac_numeric

recursive logical function mfrac_quadratic(id)
integer, intent(in) :: id
mfrac_quadratic = is_affine_id(pool(id)%args(1)) .and. is_constant_id(pool(id)%args(2))
end function mfrac_quadratic

recursive logical function mfrac_quad_term(id)
integer, intent(in) :: id
mfrac_quad_term = is_constant_id(pool(id)%args(2))
end function mfrac_quad_term

recursive function trinv_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
real(kind=dp), allocatable :: w(:)
allocate (v(1, 1))
if (sqrt(sum((vals(1)%a - transpose(vals(1)%a))**2)) >= 1.0e-8_dp) then
   v(1, 1) = pos_inf()
   return
end if
w = eigvals(vals(1)%a)
if (minval(w) <= 0.0_dp) then
   v(1, 1) = pos_inf()
else
   v(1, 1) = sum(1.0_dp/w)
end if
if (.false.) v = id
end function trinv_numeric

recursive function vne_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
real(kind=dp), allocatable :: w(:)
integer :: i
w = eigvals(vals(1)%a)
allocate (v(1, 1))
v(1, 1) = 0.0_dp
do i = 1, size(w)
   if (w(i) > 0.0_dp) then
      v(1, 1) = v(1, 1) - w(i)*log(w(i))
   else if (w(i) < 0.0_dp) then
      v(1, 1) = neg_inf()
      exit
   end if
end do
if (.false.) v = id
end function vne_numeric

!> cvxpy's quantum_rel_entr.numeric: -sum(entr(w1)) - u' log(w2), u = w1' |V' W|^2
recursive function qre_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
real(kind=dp), allocatable :: w1(:), w2(:), vv(:, :), ww(:, :), u(:)
real(kind=dp), parameter :: tol = 1.0e-6_dp
integer :: n, i
n = size(vals(1)%a, 1)
allocate (w1(n), w2(n), vv(n, n), ww(n, n), v(1, 1))
call eigh(symm(vals(1)%a), w1, vv)
call eigh(symm(vals(2)%a), w2, ww)
u = matmul(w1, matmul(transpose(vv), ww)**2)
if (any(w1 < -tol) .or. any(w2 < -tol)) then
   v(1, 1) = pos_inf()
   return
end if
w1 = max(w1, 0.0_dp)
w2 = max(w2, 0.0_dp)
v(1, 1) = 0.0_dp
do i = 1, n
   if (w1(i) > 0.0_dp) v(1, 1) = v(1, 1) + w1(i)*log(w1(i))
end do
do i = 1, n
   if (u(i) /= 0.0_dp) v(1, 1) = v(1, 1) - u(i)*log(w2(i))
end do
if (.false.) v = id
end function qre_numeric

! ================================ canonicalizers =========================================

recursive subroutine lmax_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
call lmax_core(args(1), out, cons)
if (.false.) out%id = id
end subroutine lmax_canon

!> lambda_sum_largest_canon: Z psd, lambda_max_canon(X - Z) = t, k t + trace(Z) (cvxpy uses
!> the original argument X)
recursive subroutine lsl_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
type(expr) :: x
real(kind=dp) :: k
x = expr_of(pool(id)%args(1))
k = pool(id)%rpar(1)
call lsl_core(x, k, out, cons)
if (.false.) out = args(1)
end subroutine lsl_canon

recursive subroutine lsl_core(x, k, out, cons)
type(expr), intent(in) :: x
real(kind=dp), intent(in) :: k
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
type(expr) :: z, t
integer :: n
n = nrows(x)
z = variable(n, n, psd=.true.)
call lmax_core(x - z, t, cons)
out = k*t + trace(z)
end subroutine lsl_core

!> sigma_max_canon: t with PSD([t I, A; A', t I])
recursive subroutine smax_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
type(expr) :: a, t, blocks(2, 2)
a = args(1)
t = variable(1, 1)
blocks(1, 1) = t*eye_c(nrows(a))
blocks(1, 2) = a
blocks(2, 1) = transpose(a)
blocks(2, 2) = t*eye_c(ncols(a))
cons = [psd(bmat(blocks))]
out = t
if (.false.) out%id = id
end subroutine smax_canon

!> normNuc_canon: U, V symmetric with [U, A; A', V] psd, (trace(U) + trace(V))/2
recursive subroutine nuc_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
type(expr) :: a, u, v, blocks(2, 2)
a = args(1)
u = variable(nrows(a), nrows(a), symmetric=.true.)
v = variable(ncols(a), ncols(a), symmetric=.true.)
blocks(1, 1) = u
blocks(1, 2) = a
blocks(2, 1) = transpose(a)
blocks(2, 2) = v
cons = [psd(bmat(blocks))]
out = 0.5_dp*(trace(u) + trace(v))
if (.false.) out%id = id
end subroutine nuc_canon

!> log_det_canon: z (upper triangle of Z, row by row), D = diag(diag(Z)),
!> PSD([D, Z; Z', A]), log_canon(diag(Z)) = t, sum(t)
recursive subroutine logdet_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
type(expr) :: a, z, zm, d, dm, t, blocks(2, 2)
real(kind=dp), allocatable :: p(:, :)
integer :: n, i, j, k
a = args(1)
n = nrows(a)
z = variable(n*(n + 1)/2, 1)
! vec_to_upper_tri(z): Z(i, j) = z(k), k running over the upper triangle row by row
allocate (p(n*n, n*(n + 1)/2))
p = 0.0_dp
k = 0
do i = 1, n
   do j = i, n
      k = k + 1
      p((j - 1)*n + i, k) = 1.0_dp
   end do
end do
zm = linear_map(z, csc_from_dense(p), n, n)
d = diag(zm)
dm = diag(d)
blocks(1, 1) = dm
blocks(1, 2) = zm
blocks(2, 1) = transpose(zm)
blocks(2, 2) = a
t = variable(n, 1)
cons = [psd(bmat(blocks)), expcone(t, ones_n(n), d)]
out = sum(t)
if (.false.) out%id = id
contains
   recursive type(expr) function ones_n(m) result(e)
   integer, intent(in) :: m
   real(kind=dp), allocatable :: o(:, :)
   allocate (o(m, 1))
   o = 1.0_dp
   e = constant(o)
   end function ones_n
end subroutine logdet_canon

!> matrix_frac_canon: T symmetric with PSD([P, X; X', T]) (and upper_tri(P) ==
!> upper_tri(P') if P is not known to be symmetric), trace(T)
recursive subroutine mfrac_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
type(expr) :: x, p, t, blocks(2, 2)
x = args(1)
p = args(2)
t = variable(ncols(x), ncols(x), symmetric=.true.)
blocks(1, 1) = p
blocks(1, 2) = x
blocks(2, 1) = transpose(x)
blocks(2, 2) = t
cons = [psd(bmat(blocks))]
if (.not. sym_expr(p%id)) cons = [cons, upper_tri(p) == upper_tri(transpose(p))]
out = trace(t)
if (.false.) out%id = id
end subroutine mfrac_canon

!> tr_inv_canon: u_i with [X, e_i; e_i', u_i] psd, sum(u_i)
recursive subroutine trinv_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
type(expr) :: x, u, ei, blocks(2, 2)
real(kind=dp), allocatable :: e(:, :)
integer :: n, i
x = args(1)
n = nrows(x)
allocate (cons(0), e(n, 1))
do i = 1, n
   e = 0.0_dp
   e(i, 1) = 1.0_dp
   ei = constant(e)
   u = variable(1, 1)
   blocks(1, 1) = x
   blocks(1, 2) = ei
   blocks(2, 1) = transpose(ei)
   blocks(2, 2) = u
   cons = [cons, psd(bmat(blocks))]
   if (i == 1) then
      out = u
   else
      out = out + u
   end if
end do
if (.false.) out%id = id
end subroutine trinv_canon

!> von_neumann_entr_canon: eigenvalue majorization by x (lambda_sum_largest(N, r) <=
!> sum(x(1:r)), trace(N) == sum(x), x decreasing) and t <= sum(entr(x)); with quad_approx
!> the exponential cone is replaced by RelEntrConeQuad_canon
recursive subroutine vne_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
type(expr) :: nm, x, t, epi, hypos
type(constraint), allocatable :: c(:)
real(kind=dp), allocatable :: o(:, :)
integer :: n, r, qa(2)
nm = args(1)
n = nrows(nm)
qa = pool(id)%ipar(1:2)
x = variable(n, 1)
t = variable(1, 1)
allocate (cons(0))
do r = 1, n - 1
   call lsl_core(nm, real(r, dp), epi, c)
   cons = [cons, c, nonneg(sum(slice(x, 1, r, 1, 1)) - epi)]
end do
cons = [cons, zero(trace(nm) - sum(x))]
if (n > 1) cons = [cons, nonneg(slice(x, 1, n - 1, 1, 1) - slice(x, 2, n, 1, 1))]
hypos = variable(n, 1)
allocate (o(n, 1))
o = 1.0_dp
if (qa(1) > 0) then
   ! ExpCone(hypos, x, 1).as_quad_approx(m, k) = RelEntrConeQuad(x, 1, -hypos, m, k)
   call rel_entr_cone_quad(x, constant(o), -hypos, qa(1), qa(2), c)
   cons = [cons, c]
else
   cons = [cons, expcone(hypos, x, constant(o))]
end if
cons = [cons, nonneg(sum(hypos) - t)]
out = t
end subroutine vne_canon

!> cvxpy's rotated_quad_cone(X, y, z): ||X(i, :)||^2 <= y(i) z(i) as
!> SOC(y + z, [y - z, 2 X], axis 1)
recursive type(constraint) function rotated_quad_cone(xm, y, z) result(c)
type(expr), intent(in) :: xm, y, z
integer :: m
m = nsize(y)
c = soc(y + z, hstack([reshape(y - z, [m, 1]), 2.0_dp*reshape(xm, [m, nsize(xm)/m])]), &
   axis=1)
end function rotated_quad_cone

!> RelEntrConeQuad_canon: the quadrature approximation of x log(x/y) <= z (vectors of size
!> n, as columns): lead constraint first, then the others
recursive subroutine rel_entr_cone_quad(x, y, z, m, k, cons)
type(expr), intent(in) :: x, y, z
integer, intent(in) :: m, k
type(constraint), allocatable, intent(out) :: cons(:)
type(expr) :: zv, tv, epi, zi1, ti, off
real(kind=dp), allocatable :: w(:), t(:), wr(:, :)
integer :: n, i
n = nsize(x)
zv = variable(k + 1, n)
call gauss_legendre(m, w, t)
tv = variable(m, n)
wr = reshape(w, [1, m])
cons = [zero(reshape(wr .mm. tv, [n, 1]) + z/(2.0_dp**k)), zero(row(zv, 0) - y)]
do i = 0, k - 1
   epi = row(zv, i)
   zi1 = row(zv, i + 1)
   cons = [cons, rotated_quad_cone(zi1, epi, x), epi >= 0.0_dp, x >= 0.0_dp]
end do
do i = 0, m - 1
   ti = row(tv, i)
   off = (-sqrt(t(i + 1)))*ti
   epi = row(zv, k) - x - ti
   cons = [cons, rotated_quad_cone(off, epi, x - t(i + 1)*ti), epi >= 0.0_dp, &
      x - t(i + 1)*ti >= 0.0_dp]
end do
contains
   !> row i (0-based) of a matrix variable as a column
   recursive type(expr) function row(a, i0) result(e)
   type(expr), intent(in) :: a
   integer, intent(in) :: i0
   e = reshape(slice(a, i0 + 1, i0 + 1, 1, ncols(a)), [ncols(a), 1])
   end function row
end subroutine rel_entr_cone_quad

!> quantum_rel_entr_canon with OpRelEntrConeQuad_canon: epi symmetric,
!> lead Zero(sum_i w_i T_i + epi/2^k), Zero(Z_0 - kron(I, Y)),
!> [Z_i, Z_i+1; Z_i+1', kron(X, I)] psd, [Z_k - kron(X, I) - T_i, -sqrt(t_i) T_i;
!> -sqrt(t_i) T_i', kron(X, I) - t_i T_i] psd; objective e' epi e, e = vec(I)
recursive subroutine qre_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
type(expr) :: first, second, epi, off, s, blocks(2, 2)
type(expr), allocatable :: zs(:), ts(:)
real(kind=dp), allocatable :: w(:), t(:), e(:, :), im(:, :)
integer :: n, n2, m, k, i
n = nrows(args(1))
n2 = n*n
m = pool(id)%ipar(1)
k = pool(id)%ipar(2)
im = eye_m(n)
first = kron(args(1), im)
second = kron(im, args(2))
epi = variable(n2, n2, symmetric=.true.)
allocate (zs(0:k), ts(0:m - 1))
do i = 0, k
   zs(i) = variable(n2, n2, symmetric=.true.)
end do
do i = 0, m - 1
   ts(i) = variable(n2, n2, symmetric=.true.)
end do
call gauss_legendre(m, w, t)
s = w(1)*ts(0)
do i = 1, m - 1
   s = s + w(i + 1)*ts(i)
end do
cons = [zero(s + epi/(2.0_dp**k)), zero(zs(0) - second)]
do i = 0, k - 1
   blocks(1, 1) = zs(i)
   blocks(1, 2) = zs(i + 1)
   blocks(2, 1) = transpose(zs(i + 1))
   blocks(2, 2) = first
   cons = [cons, psd(bmat(blocks))]
end do
do i = 0, m - 1
   off = (-sqrt(t(i + 1)))*ts(i)
   blocks(1, 1) = zs(k) - first - ts(i)
   blocks(1, 2) = off
   blocks(2, 1) = transpose(off)
   blocks(2, 2) = first - t(i + 1)*ts(i)
   cons = [cons, psd(bmat(blocks))]
end do
e = reshape(vecf(im), [n2, 1])
out = (transpose(e) .mm. epi) .mm. e
end subroutine qre_canon

end module cvf_atoms_psd
