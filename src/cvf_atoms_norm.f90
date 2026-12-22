!> Norm atoms: norm1, norm_inf, pnorm (any p /= 0, with the SOC rational approximation or
!> power cones), norm2, norm (vector norms and the matrix 1, inf and Frobenius norms),
!> mixed_norm and total variation (tv).  Translated from cvxpy atoms/{norm1,norm_inf,pnorm,
!> norm,mixed_norm,total_variation}.py, reductions/eliminate_pwl/canonicalizers/{norm1,
!> norm_inf}_canon.py and reductions/dcp2cone/canonicalizers/pnorm_canon.py (cvxpy 1.9.4).
!>
!> pnorm(x, p) is cvxpy's PnormApprox by default: p is replaced by a rational approximation
!> (pow_high, pow_mid, pow_neg with max_denom) and the canonicalization uses gm_constrs (SOC
!> only); approx = .false. gives cvxpy's Pnorm with power cones.  dim (1: columns, 2: rows,
!> as in sum) is supported for norm1, norm_inf and pnorm with p = 2, as in cvxpy.
!> The matrix 2-norm (sigma_max) and the nuclear norm are not translated here.
module cvf_atoms_norm
use cvf_kinds, only: dp, raise_error, cvf_value_error, cvf_not_implemented, pos_inf, &
   neg_inf, is_finite
use cvf_expression
use cvf_atoms_affine
use cvf_constraint
use cvf_canon, only: register_canon
use cvf_atoms_pwl, only: abs, abs_canon_expr, reduce_shape, reduce_dim, promote_reduced, max
use cvf_power_tools
implicit none
private

public :: norm1, norm_inf, pnorm, norm2, norm, mixed_norm, tv, total_variation

integer, save :: k_norm1 = 0, k_norm_inf = 0, k_pnorm = 0

interface norm2
   module procedure norm2_e
end interface
interface norm
   module procedure norm_r, norm_c
end interface
interface tv
   module procedure tv_e, tv_list
end interface
interface total_variation
   module procedure tv_e, tv_list
end interface

contains

recursive subroutine init_atoms()
type(atom_rules) :: r
if (k_norm1 > 0) return
r = atom_rules()
r%name = 'norm1'
r%atom_convex => always
r%atom_concave => never
r%incr => arg_nonneg
r%decr => arg_nonpos
r%sign => nonneg_sign
r%numeric => norm1_numeric
k_norm1 = register_atom(r)
call register_canon(k_norm1, cone=norm1_canon)
r%name = 'norm_inf'
r%numeric => norm_inf_numeric
k_norm_inf = register_atom(r)
call register_canon(k_norm_inf, cone=norm_inf_canon)
r = atom_rules()
r%name = 'pnorm'
r%atom_convex => pnorm_convex
r%atom_concave => pnorm_concave
r%incr => pnorm_incr
r%decr => pnorm_decr
r%sign => nonneg_sign
r%numeric => pnorm_numeric
k_pnorm = register_atom(r)
call register_canon(k_pnorm, cone=pnorm_canon)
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

recursive logical function arg_nonneg(id, i)
integer, intent(in) :: id, i
arg_nonneg = is_nonneg_id(pool(id)%args(1))
if (.false.) arg_nonneg = i > 0
end function arg_nonneg

recursive logical function arg_nonpos(id, i)
integer, intent(in) :: id, i
arg_nonpos = is_nonpos_id(pool(id)%args(1))
if (.false.) arg_nonpos = i > 0
end function arg_nonpos

recursive subroutine nonneg_sign(id, nn, np)
integer, intent(in) :: id
logical, intent(out) :: nn, np
nn = .true.
np = .false.
if (.false.) nn = id > 0
end subroutine nonneg_sign

recursive type(expr) function axis_atom(kind, x, dim, keepdims, ipar, rpar) result(e)
integer, intent(in) :: kind
type(expr), intent(in) :: x
integer, intent(in) :: dim
logical, intent(in), optional :: keepdims
integer, intent(in), optional :: ipar(:)
real(kind=dp), intent(in), optional :: rpar(:)
integer :: m, n
logical :: keep
integer, allocatable :: ip(:)
keep = .false.
if (present(keepdims)) keep = keepdims
call reduce_shape(nrows(x), ncols(x), dim, keep, m, n)
ip = [dim, merge(1, 0, keep)]
if (present(ipar)) ip = [ip, ipar]
if (present(rpar)) then
   e%id = new_node(kind, m, n, args=[x%id], ipar=ip, rpar=rpar)
else
   e%id = new_node(kind, m, n, args=[x%id], ipar=ip)
end if
end function axis_atom

!> the p-norm of each fiber of a along dim (0: all entries) as cvxpy's numeric
recursive function fiber_norms(a, dim, rows, cols, p) result(v)
real(kind=dp), intent(in) :: a(:, :)
integer, intent(in) :: dim, rows, cols
real(kind=dp), intent(in) :: p
real(kind=dp), allocatable :: v(:, :)
real(kind=dp), allocatable :: r(:)
integer :: j
select case (dim)
case (0)
   r = [pn(reshape(a, [size(a)]))]
case (1)
   allocate (r(size(a, 2)))
   do j = 1, size(a, 2)
      r(j) = pn(a(:, j))
   end do
case default
   allocate (r(size(a, 1)))
   do j = 1, size(a, 1)
      r(j) = pn(a(j, :))
   end do
end select
v = reshape(r, [rows, cols])
contains
   recursive real(kind=dp) function pn(x)
   real(kind=dp), intent(in) :: x(:)
   if (p == pos_inf()) then
      pn = maxval(abs(x))
   else if (p == 1.0_dp) then
      pn = sum(abs(x))
   else if (p < 1.0_dp .and. any(x < 0.0_dp)) then
      pn = neg_inf()
   else if (p < 0.0_dp .and. any(x == 0.0_dp)) then
      pn = 0.0_dp
   else if (p == 2.0_dp) then
      pn = sqrt(sum(x**2))
   else
      pn = sum(abs(x)**p)**(1.0_dp/p)
   end if
   end function pn
end function fiber_norms

! ================================ norm1 / norm_inf =======================================

!> sum of the absolute values of the entries, or along dim (1: columns, 2: rows)
recursive type(expr) function norm1(x, dim, keepdims) result(e)
type(expr), intent(in) :: x
integer, intent(in), optional :: dim
logical, intent(in), optional :: keepdims
call init_atoms()
e = axis_atom(k_norm1, x, reduce_dim(x, dim), keepdims)
end function norm1

!> largest absolute value of the entries, or along dim
recursive type(expr) function norm_inf(x, dim, keepdims) result(e)
type(expr), intent(in) :: x
integer, intent(in), optional :: dim
logical, intent(in), optional :: keepdims
call init_atoms()
e = axis_atom(k_norm_inf, x, reduce_dim(x, dim), keepdims)
end function norm_inf

recursive function norm1_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
v = fiber_norms(vals(1)%a, pool(id)%ipar(1), pool(id)%rows, pool(id)%cols, 1.0_dp)
end function norm1_numeric

recursive function norm_inf_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
v = fiber_norms(vals(1)%a, pool(id)%ipar(1), pool(id)%rows, pool(id)%cols, pos_inf())
end function norm_inf_numeric

!> cvxpy's norm1_canon: sum(abs_canon(x), axis)
recursive subroutine norm1_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
type(expr) :: t
integer :: d
logical :: keep
d = pool(id)%ipar(1)
keep = pool(id)%ipar(2) == 1
call abs_canon_expr(args(1), t, cons)
if (d == 0) then
   out = sum(t)
else
   out = sum(t, dim=d, keepdims=keep)
end if
end subroutine norm1_canon

!> cvxpy's norm_inf_canon: t with x <= t, x + t >= 0 (t broadcast)
recursive subroutine norm_inf_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
type(expr) :: pt
integer :: d, m, n
d = pool(id)%ipar(1)
m = pool(id)%rows
n = pool(id)%cols
out = variable(m, n)
pt = promote_reduced(out, d, nrows(args(1)), ncols(args(1)))
cons = [args(1) <= pt, args(1) + pt >= 0.0_dp]
end subroutine norm_inf_canon

! ================================ pnorm ==================================================

!> the p-norm (sum |x_i|^p)^(1/p) of the entries (p = 1 and p = +inf give norm1 and
!> norm_inf); p < 1 (p /= 0) gives a concave function of x >= 0.  dim (p = 2 only): of each
!> column (1) or row (2).  approx (default .true.): rational approximation of p with
!> denominators up to max_denom (default 1024) and SOC constraints; .false.: power cones.
recursive type(expr) function pnorm(x, p, dim, keepdims, max_denom, approx) result(e)
type(expr), intent(in) :: x
real(kind=dp), intent(in) :: p
integer, intent(in), optional :: dim, max_denom
logical, intent(in), optional :: keepdims, approx
integer :: md, d
logical :: apx
type(fraction) :: pu, w(2)
md = 1024
if (present(max_denom)) md = max_denom
apx = .true.
if (present(approx)) apx = approx
if (p == 1.0_dp) then
   e = norm1(x, dim, keepdims)
   return
else if (p == pos_inf()) then
   e = norm_inf(x, dim, keepdims)
   return
else if (p == 0.0_dp .or. .not. is_finite(p)) then
   call raise_error(cvf_value_error, 'pnorm: invalid p')
end if
call init_atoms()
d = reduce_dim(x, dim)
if (d /= 0 .and. p /= 2.0_dp) call raise_error(cvf_value_error, &
   'The axis parameter is only supported for p=2.')
if (apx) then
   if (p < 0.0_dp) then
      call pow_neg(p, md, .true., pu, w)
   else if (p < 1.0_dp) then
      call pow_mid(p, md, .true., pu, w)
   else
      call pow_high(p, md, .true., pu, w)
   end if
   e = axis_atom(k_pnorm, x, d, keepdims, ipar=[1, int(pu%num), int(pu%den)], &
      rpar=[frac_to_real(pu), p])
else
   e = axis_atom(k_pnorm, x, d, keepdims, ipar=[0, 0, 1], rpar=[p, p])
end if
end function pnorm

!> the Euclidean norm (cvxpy's norm2): of a vector, or along dim; a matrix without dim
!> would be the spectral norm (sigma_max), not translated here
recursive type(expr) function norm2_e(x, dim) result(e)
type(expr), intent(in) :: x
integer, intent(in), optional :: dim
e = norm_r(x, 2.0_dp, dim)
end function norm2_e

!> the p used by the atom (the approximated p of PnormApprox)
recursive real(kind=dp) function p_of(id)
integer, intent(in) :: id
p_of = pool(id)%rpar(1)
end function p_of

recursive logical function pnorm_convex(id)
integer, intent(in) :: id
pnorm_convex = p_of(id) > 1.0_dp
end function pnorm_convex

recursive logical function pnorm_concave(id)
integer, intent(in) :: id
pnorm_concave = p_of(id) < 1.0_dp
end function pnorm_concave

recursive logical function pnorm_incr(id, i)
integer, intent(in) :: id, i
pnorm_incr = p_of(id) < 1.0_dp .or. (p_of(id) > 1.0_dp .and. is_nonneg_id(pool(id)%args(1)))
if (.false.) pnorm_incr = i > 0
end function pnorm_incr

recursive logical function pnorm_decr(id, i)
integer, intent(in) :: id, i
pnorm_decr = p_of(id) > 1.0_dp .and. is_nonpos_id(pool(id)%args(1))
if (.false.) pnorm_decr = i > 0
end function pnorm_decr

recursive function pnorm_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
v = fiber_norms(vals(1)%a, pool(id)%ipar(1), pool(id)%rows, pool(id)%cols, p_of(id))
end function pnorm_numeric

!> cvxpy's pnorm_approx_canon / pnorm_exact_canon
recursive subroutine pnorm_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
type(expr) :: x, t, r, pt
type(constraint), allocatable :: c(:)
type(fraction) :: p
real(kind=dp) :: pr
integer :: d, m, n, i
logical :: apx
d = pool(id)%ipar(1)
apx = pool(id)%ipar(3) == 1
m = pool(id)%rows
n = pool(id)%cols
pr = pool(id)%rpar(1)
if (apx) p = frac(pool(id)%ipar(4), pool(id)%ipar(5))
x = args(1)
t = variable(m, n)
if (pr == 2.0_dp) then
   ! _pnorm_p2_canon
   if (d == 0) then
      cons = [soc(t, vec(x))]
   else
      cons = [soc(vec(t), x, axis=d - 1)]
   end if
   out = t
   return
end if
allocate (cons(0))
if (pr > 1.0_dp) then
   call abs_canon_expr(args(1), x, c)
   cons = [cons, c]
end if
r = variable(nrows(x), ncols(x))
cons = [cons, sum(r) == t]
pt = constant(reshape([(1.0_dp, i=1, nsize(x))], [nrows(x), ncols(x)]))*t
if (apx) then
   if (pr < 0.0_dp) then
      ! (-p/(1-p), 1/(1-p))
      c = gm_constrs(pt, [x, r], [frac_div(frac_sub(frac(0), p), frac_sub(frac(1), p)), &
         frac_div(frac(1), frac_sub(frac(1), p))])
   else if (pr < 1.0_dp) then
      c = gm_constrs(r, [x, pt], [p, frac_sub(frac(1), p)])
   else
      c = gm_constrs(x, [r, pt], [frac_div(frac(1), p), frac_sub(frac(1), frac_div(frac(1), p))])
   end if
else
   if (pr < 0.0_dp) then
      c = [powcone3d(vec(x), vec(r), vec(pt), -pr/(1.0_dp - pr))]
   else if (pr < 1.0_dp) then
      c = [powcone3d(vec(x), vec(pt), vec(r), pr)]
   else
      c = [powcone3d(vec(r), vec(pt), vec(x), 1.0_dp/pr)]
   end if
end if
cons = [cons, c]
out = t
end subroutine pnorm_canon

! ================================ norm ===================================================

!> cvxpy's norm(x, p): for a vector (or a matrix with dim) the vector p-norm (pnorm,
!> norm1, norm_inf); for a matrix without dim the induced 1-norm (max column sum, p = 1) and
!> inf-norm (max row sum, p = +inf).  The spectral norm (p = 2 of a matrix) is not
!> translated (sigma_max).
recursive type(expr) function norm_r(x, p, dim, keepdims) result(e)
type(expr), intent(in) :: x
real(kind=dp), intent(in) :: p
integer, intent(in), optional :: dim
logical, intent(in), optional :: keepdims
logical :: is_matrix
is_matrix = nrows(x) > 1 .and. ncols(x) > 1
if (.not. present(dim) .and. is_matrix) then
   if (p == 1.0_dp) then
      e = max(norm1(x, dim=1))
   else if (p == pos_inf()) then
      e = max(norm1(x, dim=2))
   else if (p == 2.0_dp) then
      call raise_error(cvf_not_implemented, 'norm: the matrix 2-norm (sigma_max) is not '// &
         'available in cvf_atoms_norm')
   else
      call raise_error(cvf_value_error, 'Unsupported matrix norm.')
   end if
else if (p == 1.0_dp .or. nsize(x) == 1) then
   e = norm1(x, dim, keepdims)
else if (p == pos_inf()) then
   e = norm_inf(x, dim, keepdims)
else
   e = pnorm(x, p, dim, keepdims)
end if
end function norm_r

!> norm(x, 'fro'), norm(x, 'inf'), norm(x, 'nuc') (the nuclear norm is not translated here)
recursive type(expr) function norm_c(x, p, dim, keepdims) result(e)
type(expr), intent(in) :: x
character(len=*), intent(in) :: p
integer, intent(in), optional :: dim
logical, intent(in), optional :: keepdims
select case (p)
case ('fro')
   if (present(dim)) call raise_error(cvf_value_error, &
      "The axis parameter is not supported for the 'fro' norm.")
   e = pnorm(vec(x), 2.0_dp)
case ('inf', 'Inf')
   e = norm_r(x, pos_inf(), dim, keepdims)
case ('nuc')
   call raise_error(cvf_not_implemented, 'norm: the nuclear norm is not available in '// &
      'cvf_atoms_norm')
case default
   call raise_error(cvf_value_error, 'Unsupported norm option '//p)
end select
end function norm_c

!> cvxpy's mixed_norm(X, p, q) = norm(norm(X, p, axis=1), q): the q-norm of the p-norms of
!> the rows of X
recursive type(expr) function mixed_norm(x, p, q) result(e)
type(expr), intent(in) :: x
real(kind=dp), intent(in), optional :: p, q
real(kind=dp) :: pp, qq
pp = 2.0_dp
qq = 1.0_dp
if (present(p)) pp = p
if (present(q)) qq = q
e = norm_r(norm_r(x, pp, dim=2), qq)
end function mixed_norm

! ================================ total variation ========================================

!> total variation of a vector (sum of |x(i+1) - x(i)|) or of a matrix (sum of the
!> Euclidean norms of the discrete gradients), cvxpy's tv
recursive type(expr) function tv_e(x) result(e)
type(expr), intent(in) :: x
e = tv_list([x])
end function tv_e

!> total variation of several matrices of the same shape (cvxpy's tv(value, *args)): the
!> gradients of all of them enter each norm
recursive type(expr) function tv_list(list) result(e)
type(expr), intent(in) :: list(:)
type(expr), allocatable :: diffs(:)
type(expr) :: x
integer :: m, n, k, length
x = list(1)
m = nrows(x)
n = ncols(x)
if (m*n == 1) call raise_error(cvf_value_error, 'tv cannot take a scalar argument.')
if (m == 1 .or. n == 1) then
   e = norm_r(vec_diff(x), 1.0_dp)
   return
end if
allocate (diffs(2*size(list)))
do k = 1, size(list)
   diffs(2*k - 1) = slice(list(k), 1, m - 1, 2, n) - slice(list(k), 1, m - 1, 1, n - 1)
   diffs(2*k) = slice(list(k), 2, m, 1, n - 1) - slice(list(k), 1, m - 1, 1, n - 1)
end do
length = (m - 1)*(n - 1)
do k = 1, size(diffs)
   diffs(k) = reshape(diffs(k), [1, length])
end do
e = sum(norm_r(vstack(diffs), 2.0_dp, dim=1))
end function tv_list

!> x(2:) - x(1:n-1) of a vector
recursive type(expr) function vec_diff(x) result(e)
type(expr), intent(in) :: x
integer :: n, i
n = nsize(x)
e = index(x, [(i, i=2, n)]) - index(x, [(i, i=1, n - 1)])
end function vec_diff

end module cvf_atoms_norm
