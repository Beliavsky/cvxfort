!> Atoms whose canonicalizations use the exponential cone: exp, log, entr, kl_div, rel_entr,
!> log_sum_exp, logistic, log1p, xexp, loggamma and log_normcdf (cvxpy's approximations), and
!> normcdf (not DCP: rules and value only).  Translated from cvxpy atoms/elementwise/{exp,log,
!> entr,kl_div,rel_entr,logistic,log1p,xexp,loggamma,log_normcdf,normcdf}.py,
!> atoms/log_sum_exp.py and reductions/dcp2cone/canonicalizers/{exp,log,entr,kl_div,rel_entr,
!> logistic,log1p,log_sum_exp,xexp}_canon.py, with power_approx_canon (p = 2), maximum_canon
!> and the quadratic power_canon where loggamma and log_normcdf need them.
!>
!> In cvxpy, loggamma and log_normcdf are functions building a maximum/power expression;
!> here each is one registered atom whose canonicalizer reproduces the variables and
!> constraints, in cvxpy's order, of the canonicalization of that expression, so that the
!> stuffed data are the same.  Elementwise atoms with two arguments broadcast a scalar
!> argument.  log_sum_exp reduces along dim as the core's sum: 0 all entries, 1 columns
!> (cvxpy's axis=0), 2 rows (axis=1).
!>
!> DPP: no canonicalizer reads the value of an argument, and no rule requires a constant
!> argument (MatrixFrac's is_quadratic / has_quadratic_term test is_constant_id, which is
!> false for parameters in the DPP scope), so parameter-affine arguments are allowed.
module cvf_atoms_exp
use cvf_kinds, only: dp, nan, pos_inf, neg_inf, raise_error, cvf_value_error
use cvf_sparse, only: csc_matrix, csc_identity
use cvf_expression
use cvf_atoms_affine
use cvf_constraint
use cvf_canon, only: register_canon
use cvf_atoms_quad, only: symbolic_quad_form
implicit none
private

public :: exp, log, entr, kl_div, rel_entr, log_sum_exp, logistic, log1p, xexp, loggamma, &
   log_normcdf, normcdf, gm_soc, ones_const

integer, save :: k_exp = 0, k_log = 0, k_entr = 0, k_kl = 0, k_rel = 0, k_lse = 0, &
   k_logistic = 0, k_log1p = 0, k_xexp = 0, k_loggamma = 0, k_lncdf = 0, k_ncdf = 0

!> cvxpy's log_normcdf approximation: weights A = diag(sqrt(c)) and breakpoints b
real(kind=dp), parameter :: lncdf_c(7) = [0.02301291_dp, 0.08070214_dp, 0.16411522_dp, &
   0.09003495_dp, 0.08200854_dp, 0.01371543_dp, 0.04641081_dp]
real(kind=dp), parameter :: lncdf_b(7) = [3.0_dp, 2.0_dp, 1.0_dp, 0.0_dp, -1.0_dp, -2.5_dp, &
   -3.5_dp]

interface exp
   module procedure exp_e
end interface
interface log
   module procedure log_e
end interface
interface kl_div
   module procedure kl_div_ee, kl_div_er1, kl_div_r1e, kl_div_er0
end interface
interface rel_entr
   module procedure rel_entr_ee, rel_entr_er1, rel_entr_r1e, rel_entr_er0
end interface

contains

recursive subroutine init_atoms()
if (k_exp > 0) return
k_exp = reg('exp', always, never, always2, never2, s_nonneg, exp_numeric)
call register_canon(k_exp, cone=exp_canon)
k_log = reg('log', never, always, always2, never2, s_unknown, log_numeric)
call register_canon(k_log, cone=log_canon)
k_entr = reg('entr', never, always, never2, never2, s_unknown, entr_numeric)
call register_canon(k_entr, cone=entr_canon)
k_kl = reg('kl_div', always, never, never2, never2, s_nonneg, kl_numeric)
call register_canon(k_kl, cone=kl_canon)
k_rel = reg('rel_entr', always, never, never2, rel_decr, s_unknown, rel_numeric)
call register_canon(k_rel, cone=rel_canon)
k_lse = reg('log_sum_exp', always, never, always2, never2, s_lse, lse_numeric)
call register_canon(k_lse, cone=lse_canon)
k_logistic = reg('logistic', always, never, always2, never2, s_nonneg, logistic_numeric)
call register_canon(k_logistic, cone=logistic_canon)
k_log1p = reg('log1p', never, always, always2, never2, s_arg, log1p_numeric)
call register_canon(k_log1p, cone=log1p_canon)
k_xexp = reg('xexp', arg_nonneg, never, always2, never2, s_arg, xexp_numeric)
call register_canon(k_xexp, cone=xexp_canon)
k_loggamma = reg('loggamma', always, never, never2, never2, s_loggamma, loggamma_numeric)
call register_canon(k_loggamma, cone=loggamma_canon)
k_lncdf = reg('log_normcdf', never, always, always2, never2, s_nonpos, lncdf_numeric, &
   quad_term=always)
call register_canon(k_lncdf, cone=lncdf_cone_canon, quad=lncdf_quad_canon)
k_ncdf = reg('normcdf', never, never, always2, never2, s_nonneg, ncdf_numeric)
end subroutine init_atoms

!> register an atom with its rules
recursive integer function reg(name, cvx, ccv, incr, decr, sgn, numeric, quad_term) result(k)
character(len=*), intent(in) :: name
procedure(node_pred) :: cvx, ccv
procedure(node_arg_pred) :: incr, decr
procedure(node_sign) :: sgn
procedure(node_numeric) :: numeric
procedure(node_pred), optional :: quad_term
type(atom_rules) :: r
r = atom_rules()
r%name = name
r%atom_convex => cvx
r%atom_concave => ccv
r%incr => incr
r%decr => decr
r%sign => sgn
r%numeric => numeric
if (present(quad_term)) r%quad_term => quad_term
k = register_atom(r)
end function reg

! ================================ common rules ===========================================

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

recursive logical function arg_nonneg(id)
integer, intent(in) :: id
arg_nonneg = is_nonneg_id(pool(id)%args(1))
end function arg_nonneg

recursive logical function rel_decr(id, i)
integer, intent(in) :: id, i
rel_decr = i == 2
if (.false.) rel_decr = id > 0
end function rel_decr

recursive subroutine s_nonneg(id, nn, np)
integer, intent(in) :: id
logical, intent(out) :: nn, np
nn = .true.
np = .false.
if (.false.) nn = id > 0
end subroutine s_nonneg

recursive subroutine s_nonpos(id, nn, np)
integer, intent(in) :: id
logical, intent(out) :: nn, np
nn = .false.
np = .true.
if (.false.) nn = id > 0
end subroutine s_nonpos

recursive subroutine s_unknown(id, nn, np)
integer, intent(in) :: id
logical, intent(out) :: nn, np
nn = .false.
np = .false.
if (.false.) nn = id > 0
end subroutine s_unknown

!> the sign of the argument (log1p, xexp)
recursive subroutine s_arg(id, nn, np)
integer, intent(in) :: id
logical, intent(out) :: nn, np
nn = is_nonneg_id(pool(id)%args(1))
np = is_nonpos_id(pool(id)%args(1))
end subroutine s_arg

recursive subroutine s_lse(id, nn, np)
integer, intent(in) :: id
logical, intent(out) :: nn, np
nn = is_nonneg_id(pool(id)%args(1))
np = .false.
end subroutine s_lse

!> loggamma = maximum(...): nonnegative when an argument of the maximum is, i.e. x <= 0
recursive subroutine s_loggamma(id, nn, np)
integer, intent(in) :: id
logical, intent(out) :: nn, np
nn = is_nonpos_id(pool(id)%args(1))
np = .false.
end subroutine s_loggamma

! ================================ helpers ================================================

!> a constant array of ones
recursive type(expr) function ones_const(m, n) result(e)
integer, intent(in) :: m, n
real(kind=dp), allocatable :: a(:, :)
allocate (a(m, n))
a = 1.0_dp
e = constant(a)
end function ones_const

!> cvxpy's promote(x, shape): broadcast a scalar
recursive type(expr) function prom(x, m, n) result(e)
type(expr), intent(in) :: x
integer, intent(in) :: m, n
if (nrows(x) == m .and. ncols(x) == n) then
   e = x
else
   e = promote(x, m, n)
end if
end function prom

!> cvxpy's gm(t, x, y) of utilities/power_tools.py: t <= sqrt(x y) elementwise, as
!> SOC(vec(x + y), [vec(x - y)'; vec(2 t)'], axis 0)
recursive type(constraint) function gm_soc(t, x, y) result(c)
type(expr), intent(in) :: t, x, y
integer :: n
n = nsize(t)
c = soc(reshape(x + y, [n, 1]), vstack([reshape(x - y, [1, n]), reshape(2.0_dp*t, [1, n])]))
end function gm_soc

!> shape of the elementwise broadcast of x and y
recursive subroutine bshape(x, y, m, n)
type(expr), intent(in) :: x, y
integer, intent(out) :: m, n
if (nrows(x) == nrows(y) .and. ncols(x) == ncols(y)) then
   m = nrows(x)
   n = ncols(x)
else if (nsize(x) == 1) then
   m = nrows(y)
   n = ncols(y)
else if (nsize(y) == 1) then
   m = nrows(x)
   n = ncols(x)
else
   m = 0
   n = 0
   call raise_error(cvf_value_error, 'elementwise atom: incompatible shapes')
end if
end subroutine bshape

!> value broadcast to (m, n)
recursive function bval(a, m, n) result(v)
real(kind=dp), intent(in) :: a(:, :)
integer, intent(in) :: m, n
real(kind=dp), allocatable :: v(:, :)
if (size(a) == 1 .and. m*n /= 1) then
   allocate (v(m, n))
   v = a(1, 1)
else
   v = a
end if
end function bval

recursive type(expr) function unary(k, x) result(e)
integer, intent(in) :: k
type(expr), intent(in) :: x
e%id = new_node(k, nrows(x), ncols(x), args=[x%id])
end function unary

recursive type(expr) function binary(k, x, y) result(e)
integer, intent(in) :: k
type(expr), intent(in) :: x, y
integer :: m, n
call bshape(x, y, m, n)
e%id = new_node(k, m, n, args=[x%id, y%id])
end function binary

!> log(1 + x) accurate for small x
elemental real(kind=dp) function log1p_r(x) result(y)
real(kind=dp), intent(in) :: x
real(kind=dp) :: u
u = 1.0_dp + x
if (u == 1.0_dp) then
   y = x
else if (u <= 0.0_dp) then
   y = merge(neg_inf(), nan(), u == 0.0_dp)
else
   y = log(u)*x/(u - 1.0_dp)
end if
end function log1p_r

!> -x log x (scipy's entr): 0 at 0, -inf for x < 0
elemental real(kind=dp) function entr_r(x) result(y)
real(kind=dp), intent(in) :: x
if (x > 0.0_dp) then
   y = -x*log(x)
else if (x == 0.0_dp) then
   y = 0.0_dp
else
   y = neg_inf()
end if
end function entr_r

! ================================ constructors ===========================================

!> elementwise exponential
recursive type(expr) function exp_e(x) result(e)
type(expr), intent(in) :: x
call init_atoms()
e = unary(k_exp, x)
end function exp_e

!> elementwise natural logarithm (concave, x > 0)
recursive type(expr) function log_e(x) result(e)
type(expr), intent(in) :: x
call init_atoms()
e = unary(k_log, x)
end function log_e

!> elementwise entropy -x log x (concave)
recursive type(expr) function entr(x) result(e)
type(expr), intent(in) :: x
call init_atoms()
e = unary(k_entr, x)
end function entr

!> elementwise x log(x/y) - x + y (convex)
recursive type(expr) function kl_div_ee(x, y) result(e)
type(expr), intent(in) :: x, y
call init_atoms()
e = binary(k_kl, x, y)
end function kl_div_ee

recursive type(expr) function kl_div_er1(x, y) result(e)
type(expr), intent(in) :: x
real(kind=dp), intent(in) :: y(:)
e = kl_div_ee(x, constant(y))
end function kl_div_er1

recursive type(expr) function kl_div_r1e(x, y) result(e)
real(kind=dp), intent(in) :: x(:)
type(expr), intent(in) :: y
e = kl_div_ee(constant(x), y)
end function kl_div_r1e

recursive type(expr) function kl_div_er0(x, y) result(e)
type(expr), intent(in) :: x
real(kind=dp), intent(in) :: y
e = kl_div_ee(x, constant(y))
end function kl_div_er0

!> elementwise relative entropy x log(x/y) (convex, decreasing in y)
recursive type(expr) function rel_entr_ee(x, y) result(e)
type(expr), intent(in) :: x, y
call init_atoms()
e = binary(k_rel, x, y)
end function rel_entr_ee

recursive type(expr) function rel_entr_er1(x, y) result(e)
type(expr), intent(in) :: x
real(kind=dp), intent(in) :: y(:)
e = rel_entr_ee(x, constant(y))
end function rel_entr_er1

recursive type(expr) function rel_entr_r1e(x, y) result(e)
real(kind=dp), intent(in) :: x(:)
type(expr), intent(in) :: y
e = rel_entr_ee(constant(x), y)
end function rel_entr_r1e

recursive type(expr) function rel_entr_er0(x, y) result(e)
type(expr), intent(in) :: x
real(kind=dp), intent(in) :: y
e = rel_entr_ee(x, constant(y))
end function rel_entr_er0

!> log(sum(exp(x))) of all entries, or along dim (1: each column, cvxpy's axis=0; 2: each
!> row, axis=1); the result of a reduction is a column, or a row for dim = 1 and keepdims
recursive type(expr) function log_sum_exp(x, dim, keepdims) result(e)
type(expr), intent(in) :: x
integer, intent(in), optional :: dim
logical, intent(in), optional :: keepdims
integer :: d, kd
call init_atoms()
d = 0
kd = 0
if (present(dim)) d = dim
if (present(keepdims)) then
   if (keepdims) kd = 1
end if
select case (d)
case (0)
   e%id = new_node(k_lse, 1, 1, args=[x%id], ipar=[0, kd])
case (1)
   if (kd == 1) then
      e%id = new_node(k_lse, 1, ncols(x), args=[x%id], ipar=[1, kd])
   else
      e%id = new_node(k_lse, ncols(x), 1, args=[x%id], ipar=[1, kd])
   end if
case (2)
   e%id = new_node(k_lse, nrows(x), 1, args=[x%id], ipar=[2, kd])
case default
   call raise_error(cvf_value_error, 'log_sum_exp: dim must be 0, 1 or 2')
end select
end function log_sum_exp

!> elementwise log(1 + exp(x)) (convex, increasing)
recursive type(expr) function logistic(x) result(e)
type(expr), intent(in) :: x
call init_atoms()
e = unary(k_logistic, x)
end function logistic

!> elementwise log(1 + x) (concave, increasing)
recursive type(expr) function log1p(x) result(e)
type(expr), intent(in) :: x
call init_atoms()
e = unary(k_log1p, x)
end function log1p

!> elementwise x exp(x) (convex for x >= 0, increasing)
recursive type(expr) function xexp(x) result(e)
type(expr), intent(in) :: x
call init_atoms()
e = unary(k_xexp, x)
end function xexp

!> elementwise log of the gamma function, cvxpy's piecewise approximation (a maximum of
!> affine pieces, -0.577216 x - log x and 0.918939 - x - entr(x) - 0.5 log x); convex for
!> affine x
recursive type(expr) function loggamma(x) result(e)
type(expr), intent(in) :: x
call init_atoms()
e = unary(k_loggamma, x)
end function loggamma

!> elementwise log of the standard normal cdf, cvxpy's quadratic approximation (accurate on
!> [-4, 4]); concave and increasing
recursive type(expr) function log_normcdf(x) result(e)
type(expr), intent(in) :: x
call init_atoms()
e = unary(k_lncdf, x)
end function log_normcdf

!> elementwise standard normal cdf (neither convex nor concave: not usable in DCP problems)
recursive type(expr) function normcdf(x) result(e)
type(expr), intent(in) :: x
call init_atoms()
e = unary(k_ncdf, x)
end function normcdf

! ================================ numeric values =========================================

recursive function exp_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
v = exp(vals(1)%a)
if (.false.) v = id
end function exp_numeric

recursive function log_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
v = vals(1)%a
where (v > 0.0_dp)
   v = log(v)
elsewhere (v == 0.0_dp)
   v = neg_inf()
elsewhere
   v = nan()
end where
if (.false.) v = id
end function log_numeric

recursive function entr_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
v = entr_r(vals(1)%a)
if (.false.) v = id
end function entr_numeric

!> scipy's kl_div: x log(x/y) - x + y (x, y > 0), y (x = 0, y >= 0), inf otherwise
recursive function kl_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
real(kind=dp), allocatable :: x(:, :), y(:, :)
x = bval(vals(1)%a, pool(id)%rows, pool(id)%cols)
y = bval(vals(2)%a, pool(id)%rows, pool(id)%cols)
allocate (v(size(x, 1), size(x, 2)))
where (x > 0.0_dp .and. y > 0.0_dp)
   v = x*log(x/y) - x + y
elsewhere (x == 0.0_dp .and. y >= 0.0_dp)
   v = y
elsewhere
   v = pos_inf()
end where
end function kl_numeric

!> scipy's rel_entr: x log(x/y) (x, y > 0), 0 (x = 0, y >= 0), inf otherwise
recursive function rel_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
real(kind=dp), allocatable :: x(:, :), y(:, :)
x = bval(vals(1)%a, pool(id)%rows, pool(id)%cols)
y = bval(vals(2)%a, pool(id)%rows, pool(id)%cols)
allocate (v(size(x, 1), size(x, 2)))
where (x > 0.0_dp .and. y > 0.0_dp)
   v = x*log(x/y)
elsewhere (x == 0.0_dp .and. y >= 0.0_dp)
   v = 0.0_dp
elsewhere
   v = pos_inf()
end where
end function rel_numeric

recursive function lse_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
real(kind=dp), allocatable :: x(:, :)
integer :: i, j, d
x = vals(1)%a
d = pool(id)%ipar(1)
allocate (v(pool(id)%rows, pool(id)%cols))
select case (d)
case (0)
   v(1, 1) = lse(reshape(x, [size(x)]))
case (1)
   do j = 1, size(x, 2)
      if (pool(id)%rows == 1) then
         v(1, j) = lse(x(:, j))
      else
         v(j, 1) = lse(x(:, j))
      end if
   end do
case (2)
   do i = 1, size(x, 1)
      v(i, 1) = lse(x(i, :))
   end do
end select
contains
   recursive real(kind=dp) function lse(z)
   real(kind=dp), intent(in) :: z(:)
   real(kind=dp) :: zm
   zm = maxval(z)
   if (zm == neg_inf() .or. zm == pos_inf()) then
      lse = zm
   else
      lse = zm + log(sum(exp(z - zm)))
   end if
   end function lse
end function lse_numeric

recursive function logistic_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
v = max(vals(1)%a, 0.0_dp) + log1p_r(exp(-abs(vals(1)%a)))
if (.false.) v = id
end function logistic_numeric

recursive function log1p_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
v = log1p_r(vals(1)%a)
if (.false.) v = id
end function log1p_numeric

recursive function xexp_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
v = vals(1)%a*exp(vals(1)%a)
if (.false.) v = id
end function xexp_numeric

!> the value of cvxpy's loggamma expression (the maximum of its ten pieces)
recursive function loggamma_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
real(kind=dp) :: x, lx
integer :: i, j
v = vals(1)%a
do j = 1, size(v, 2)
   do i = 1, size(v, 1)
      x = v(i, j)
      if (x < 0.0_dp) then
         v(i, j) = nan()
      else if (x == 0.0_dp) then
         v(i, j) = pos_inf()
      else
         lx = log(x)
         v(i, j) = max(2.18382_dp - 3.62887_dp*x, 1.79241_dp - 2.4902_dp*x, &
            1.21628_dp - 1.37035_dp*x, 0.261474_dp - 0.28904_dp*x, &
            0.577216_dp - 0.577216_dp*x, -0.175517_dp + 0.03649_dp*x, &
            -1.27572_dp + 0.621514_dp*x, -0.845568_dp + 0.422784_dp*x, &
            -0.577216_dp*x - lx, 0.918939_dp - x - entr_r(x) - 0.5_dp*lx)
      end if
   end do
end do
if (.false.) v = id
end function loggamma_numeric

!> the value of cvxpy's log_normcdf expression: -sum_i (max(sqrt(c_i) (b_i - x), 0))^2
recursive function lncdf_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
integer :: i, j
v = vals(1)%a
do j = 1, size(v, 2)
   do i = 1, size(v, 1)
      v(i, j) = -sum(max(sqrt(lncdf_c)*(lncdf_b - vals(1)%a(i, j)), 0.0_dp)**2)
   end do
end do
if (.false.) v = id
end function lncdf_numeric

recursive function ncdf_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
v = 0.5_dp*erfc(-vals(1)%a/sqrt(2.0_dp))
if (.false.) v = id
end function ncdf_numeric

! ================================ canonicalizers =========================================

!> exp_canon: t with ExpCone(x, 1, t)
recursive subroutine exp_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
integer :: m, n
m = pool(id)%rows
n = pool(id)%cols
call exp_canon_x(args(1), m, n, out, cons)
end subroutine exp_canon

recursive subroutine exp_canon_x(x, m, n, t, cons)
type(expr), intent(in) :: x
integer, intent(in) :: m, n
type(expr), intent(out) :: t
type(constraint), allocatable, intent(out) :: cons(:)
type(expr) :: xp
xp = prom(x, m, n)
t = variable(m, n)
cons = [expcone(xp, ones_const(m, n), t)]
end subroutine exp_canon_x

!> log_canon: t with ExpCone(t, 1, x)
recursive subroutine log_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
call log_canon_x(args(1), pool(id)%rows, pool(id)%cols, out, cons)
end subroutine log_canon

recursive subroutine log_canon_x(x, m, n, t, cons)
type(expr), intent(in) :: x
integer, intent(in) :: m, n
type(expr), intent(out) :: t
type(constraint), allocatable, intent(out) :: cons(:)
t = variable(m, n)
cons = [expcone(t, ones_const(m, n), x)]
end subroutine log_canon_x

!> log1p_canon: log_canon of x + 1
recursive subroutine log1p_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
integer :: m, n
m = pool(id)%rows
n = pool(id)%cols
call log_canon_x(args(1) + 1.0_dp, m, n, out, cons)
end subroutine log1p_canon

!> entr_canon: t with ExpCone(t, x, 1)
recursive subroutine entr_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
integer :: m, n
m = pool(id)%rows
n = pool(id)%cols
call entr_canon_x(args(1), m, n, out, cons)
end subroutine entr_canon

recursive subroutine entr_canon_x(x, m, n, t, cons)
type(expr), intent(in) :: x
integer, intent(in) :: m, n
type(expr), intent(out) :: t
type(constraint), allocatable, intent(out) :: cons(:)
t = variable(m, n)
cons = [expcone(t, x, ones_const(m, n))]
end subroutine entr_canon_x

!> kl_div_canon: t with ExpCone(t, x, y); y - x - t
recursive subroutine kl_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
type(expr) :: x, y, t
integer :: m, n
m = pool(id)%rows
n = pool(id)%cols
x = prom(args(1), m, n)
y = prom(args(2), m, n)
t = variable(m, n)
cons = [expcone(t, x, y)]
out = y - x - t
end subroutine kl_canon

!> rel_entr_canon: t with ExpCone(t, x, y); -t
recursive subroutine rel_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
type(expr) :: x, y, t
integer :: m, n
m = pool(id)%rows
n = pool(id)%cols
x = prom(args(1), m, n)
y = prom(args(2), m, n)
t = variable(m, n)
cons = [expcone(t, x, y)]
out = -t
end subroutine rel_canon

!> logistic_canon: t0 with exp(-t0) + exp(x - t0) <= 1
recursive subroutine logistic_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
type(expr) :: t0, t1, t2
type(constraint), allocatable :: c1(:), c2(:)
integer :: m, n
m = pool(id)%rows
n = pool(id)%cols
t0 = variable(m, n)
call exp_canon_x(-t0, m, n, t1, c1)
call exp_canon_x(args(1) - t0, m, n, t2, c2)
cons = [c1, c2, t1 + t2 <= ones_const(m, n)]
out = t0
end subroutine logistic_canon

!> log_sum_exp_canon: t with sum(exp(x - t)) <= 1 (along the reduced dimension)
recursive subroutine lse_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
type(expr) :: x, t, pt, t2, obj
type(constraint), allocatable :: c1(:)
integer :: m, n, xm, xn, d
logical :: keep
m = pool(id)%rows
n = pool(id)%cols
d = pool(id)%ipar(1)
keep = pool(id)%ipar(2) == 1
x = args(1)
xm = nrows(x)
xn = ncols(x)
t = variable(m, n)
select case (d)
case (0)
   pt = prom(t, xm, xn)
case (1)
   pt = ones_const(xm, 1) .mm. reshape(t, [1, xn])
case default
   pt = reshape(t, [xm, 1]) .mm. ones_const(1, xn)
end select
call exp_canon_x(x - pt, xm, xn, t2, c1)
if (d == 0) then
   obj = sum(t2)
else
   obj = sum(t2, dim=d, keepdims=keep)
end if
cons = [c1, obj <= ones_const(m, n)]
out = t
end subroutine lse_canon

!> xexp_canon: t, u >= 0 with power_approx_canon(x^2) (t2 with gm(x, t2, 1)),
!> ExpCone(u, x, t), u >= t2, x >= 0
recursive subroutine xexp_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
type(expr) :: x, u, t, t2
integer :: m, n
m = pool(id)%rows
n = pool(id)%cols
x = args(1)
u = variable(m, n, nonneg=.true.)
t = variable(m, n, nonneg=.true.)
t2 = variable(m, n)
cons = [gm_soc(x, t2, ones_const(m, n)), expcone(u, x, t), u >= t2, x >= 0.0_dp]
out = t
end subroutine xexp_canon

!> the canonicalization of cvxpy's loggamma expression: log(x) and entr(x) of its last two
!> pieces (in the order of the expression tree; the second log(x) is the same subexpression,
!> which cvxpy's common-subexpression cache of Dcp2Cone canonicalizes once), then
!> maximum_canon: t >= each piece
recursive subroutine loggamma_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
type(expr) :: x, la, eb, t, pieces(10)
type(constraint), allocatable :: c1(:), c2(:)
integer :: m, n, i
m = pool(id)%rows
n = pool(id)%cols
x = args(1)
call log_canon_x(x, m, n, la, c1)
call entr_canon_x(x, m, n, eb, c2)
pieces(1) = 2.18382_dp - 3.62887_dp*x
pieces(2) = 1.79241_dp - 2.4902_dp*x
pieces(3) = 1.21628_dp - 1.37035_dp*x
pieces(4) = 0.261474_dp - 0.28904_dp*x
pieces(5) = 0.577216_dp - 0.577216_dp*x
pieces(6) = -0.175517_dp + 0.03649_dp*x
pieces(7) = -1.27572_dp + 0.621514_dp*x
pieces(8) = -0.845568_dp + 0.422784_dp*x
pieces(9) = (-0.577216_dp)*x - la
pieces(10) = 0.918939_dp - x - eb - 0.5_dp*la
t = variable(m, n)
cons = [c1, c2]
do i = 1, 10
   cons = [cons, t >= pieces(i)]
end do
out = t
end subroutine loggamma_canon

!> y = A (b 1' - 1 vec(x)') (7 x size(x)), the argument of the maximum in log_normcdf
recursive type(expr) function lncdf_y(x) result(y)
type(expr), intent(in) :: x
real(kind=dp) :: a(7, 7)
real(kind=dp), allocatable :: bm(:, :)
integer :: i, n
n = nsize(x)
allocate (bm(7, n))
a = 0.0_dp
do i = 1, 7
   a(i, i) = sqrt(lncdf_c(i))
   bm(i, :) = lncdf_b(i)
end do
y = a .mm. (constant(bm) - (ones_const(7, 1) .mm. reshape(x, [1, n])))
end function lncdf_y

!> maximum_canon of maximum(y, 0): t with t >= y, t >= 0
recursive subroutine lncdf_max(x, t, cons)
type(expr), intent(in) :: x
type(expr), intent(out) :: t
type(constraint), allocatable, intent(out) :: cons(:)
type(expr) :: y
y = lncdf_y(x)
t = variable(7, nsize(x))
cons = [t >= y, t >= constant(0.0_dp)]
end subroutine lncdf_max

!> conic path: maximum_canon, then power_approx_canon of the square (gm(t, t2, 1)), and
!> reshape(-sum(t2, axis=0))
recursive subroutine lncdf_cone_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
type(expr) :: t, t2
integer :: m, n
m = pool(id)%rows
n = pool(id)%cols
call lncdf_max(args(1), t, cons)
t2 = variable(7, m*n)
cons = [cons, gm_soc(t, t2, ones_const(7, m*n))]
out = reshape(-sum(t2, dim=1), [m, n])
end subroutine lncdf_cone_canon

!> quadratic path: maximum_canon, then the quadratic power_canon of the square (a new
!> variable t3 == t, since the argument is not a variable, and SymbolicQuadForm(t3, I))
recursive subroutine lncdf_quad_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
type(expr) :: t, t3, q
integer :: m, n
m = pool(id)%rows
n = pool(id)%cols
call lncdf_max(args(1), t, cons)
t3 = variable(7, m*n)
cons = [cons, t == t3]
q = symbolic_quad_form(t3, csc_identity(7*m*n, 1.0_dp), 1, .true.)
out = reshape(-sum(q, dim=1), [m, n])
end subroutine lncdf_quad_canon

end module cvf_atoms_exp
