!> Transforms of problems and objectives: the indicator function of a set of constraints and
!> the scalarizations of several objectives (weighted sum, max, log-sum-exp and targets and
!> priorities), with the arithmetic of objectives (-obj, obj + obj, obj*w, obj/w) they use.
!> Translated from cvxpy transforms/indicator.py, transforms/scalarize.py,
!> reductions/dcp2cone/canonicalizers/indicator_canon.py and problems/objective.py
!> (Objective.__neg__, __add__, __sub__, __mul__, __div__).
!>
!> cvxpy's linearize (transforms/linearize.py) is not translated: it needs the gradients of
!> the atoms (Expression.grad), which cvxfort does not implement.
module cvf_transforms
use cvf_kinds, only: dp, pos_inf, raise_error, cvf_value_error, cvf_type_error
use cvf_linalg, only: eigh
use cvf_expression
use cvf_atoms_affine
use cvf_constraint
use cvf_atoms_pwl, only: pos, maximum
use cvf_atoms_exp, only: log_sum_exp
use cvf_canon, only: register_canon
use cvf_problem, only: objective, minimize, maximize
implicit none
private

public :: indicator, weighted_sum, scalarize_max, scalarize_log_sum_exp, &
   targets_and_priorities, operator(-), operator(+), operator(*), operator(/)

integer, save :: k_ind = 0
integer, parameter :: nfield = 6   ! per constraint: kind, nargs, rows, cols, axis, nalpha

interface operator(-)
   module procedure obj_neg, obj_sub
end interface
interface operator(+)
   module procedure obj_add
end interface
interface operator(*)
   module procedure obj_mul_r, r_mul_obj
end interface
interface operator(/)
   module procedure obj_div_r
end interface

contains

! ================================ objective arithmetic ===================================

!> -Minimize(f) = Maximize(-f), -Maximize(f) = Minimize(-f)
recursive type(objective) function obj_neg(a) result(o)
type(objective), intent(in) :: a
if (a%sense > 0) then
   o = maximize(-a%e)
else
   o = minimize(-a%e)
end if
end function obj_neg

!> sum of two objectives of the same sense (cvxpy raises DCPError otherwise)
recursive type(objective) function obj_add(a, b) result(o)
type(objective), intent(in) :: a, b
if (a%sense /= b%sense) call raise_error(cvf_type_error, &
   'Problem does not follow DCP rules.')
o%sense = a%sense
o%e = a%e + b%e
end function obj_add

recursive type(objective) function obj_sub(a, b) result(o)
type(objective), intent(in) :: a, b
o = a + (-b)
end function obj_sub

!> obj*w: Minimize(f*w) if (obj is Maximize) == (w < 0), else Maximize(f*w)
recursive type(objective) function obj_mul_r(a, w) result(o)
type(objective), intent(in) :: a
real(kind=dp), intent(in) :: w
if ((a%sense < 0) .eqv. (w < 0.0_dp)) then
   o = minimize(a%e*w)
else
   o = maximize(a%e*w)
end if
end function obj_mul_r

recursive type(objective) function r_mul_obj(w, a) result(o)
real(kind=dp), intent(in) :: w
type(objective), intent(in) :: a
o = obj_mul_r(a, w)
end function r_mul_obj

recursive type(objective) function obj_div_r(a, w) result(o)
type(objective), intent(in) :: a
real(kind=dp), intent(in) :: w
o = obj_mul_r(a, 1.0_dp/w)
end function obj_div_r

! ================================ scalarize ==============================================

!> sum of objectives(i)*weights(i), all of the same sense after weighting
recursive type(objective) function weighted_sum(objectives, weights) result(o)
type(objective), intent(in) :: objectives(:)
real(kind=dp), intent(in) :: weights(:)
integer :: i
if (size(objectives) /= size(weights) .or. size(objectives) == 0) &
   call raise_error(cvf_value_error, 'weighted_sum: one weight per objective is needed.')
o = objectives(1)*weights(1)
do i = 2, size(objectives)
   o = o + objectives(i)*weights(i)
end do
end function weighted_sum

!> Minimize(maximum(f_1 w_1, ..., f_k w_k)) (cvxpy's scalarize.max)
recursive type(objective) function scalarize_max(objectives, weights) result(o)
type(objective), intent(in) :: objectives(:)
real(kind=dp), intent(in) :: weights(:)
type(expr), allocatable :: terms(:)
type(objective) :: t
integer :: i
if (size(objectives) /= size(weights) .or. size(objectives) == 0) &
   call raise_error(cvf_value_error, 'scalarize_max: one weight per objective is needed.')
allocate (terms(size(objectives)))
do i = 1, size(objectives)
   t = objectives(i)*weights(i)
   terms(i) = t%e
end do
if (size(terms) == 1) then
   o = minimize(terms(1))
else
   o = minimize(maximum(terms))
end if
end function scalarize_max

!> Minimize(log_sum_exp(gamma vstack(f_i w_i))/gamma) (cvxpy's scalarize.log_sum_exp)
recursive type(objective) function scalarize_log_sum_exp(objectives, weights, gamma) result(o)
type(objective), intent(in) :: objectives(:)
real(kind=dp), intent(in) :: weights(:)
real(kind=dp), intent(in), optional :: gamma
type(expr), allocatable :: terms(:)
type(objective) :: t
real(kind=dp) :: g
integer :: i
g = 1.0_dp
if (present(gamma)) g = gamma
if (size(objectives) /= size(weights) .or. size(objectives) == 0) call raise_error( &
   cvf_value_error, 'scalarize_log_sum_exp: one weight per objective is needed.')
allocate (terms(size(objectives)))
do i = 1, size(objectives)
   t = objectives(i)*weights(i)
   terms(i) = t%e
end do
o = minimize(log_sum_exp(g*vstack(terms))/g)
end function scalarize_log_sum_exp

!> cvxpy's targets_and_priorities: objective i (negated if priorities(i) < 0) is penalized
!> by |priorities(i)| - off_target per unit beyond targets(i), plus off_target per unit of
!> the objective; limits(i), if given, is a hard bound (an indicator) on objective i
recursive type(objective) function targets_and_priorities(objectives, priorities, targets, &
   limits, off_target) result(o)
type(objective), intent(in) :: objectives(:)
real(kind=dp), intent(in) :: priorities(:), targets(:)
real(kind=dp), intent(in), optional :: limits(:)
real(kind=dp), intent(in), optional :: off_target
type(objective) :: ob
type(expr) :: e, total, delta
real(kind=dp) :: off, tar, lim, sgn
integer :: i, n
logical :: any_min, any_max
n = size(objectives)
off = 1.0e-5_dp
if (present(off_target)) off = off_target
if (size(priorities) /= n) call raise_error(cvf_value_error, &
   'Number of objectives and priorities must match.')
if (size(targets) /= n) call raise_error(cvf_value_error, &
   'Number of objectives and targets must match.')
if (present(limits)) then
   if (size(limits) /= n) call raise_error(cvf_value_error, &
      'Number of objectives and limits must match.')
end if
if (off < 0.0_dp) call raise_error(cvf_value_error, &
   'The off_target argument must be nonnegative.')
any_min = .false.
any_max = .false.
lim = 0.0_dp
do i = 1, n
   ob = objectives(i)
   tar = targets(i)
   if (present(limits)) lim = limits(i)
   if (priorities(i) < 0.0_dp) then
      ob = -ob
      tar = -tar
      lim = -lim
   end if
   if (ob%sense > 0) then
      sgn = 1.0_dp
      any_min = .true.
   else
      sgn = -1.0_dp
      any_max = .true.
   end if
   delta = sgn*(ob%e - tar)
   e = (sgn*(abs(priorities(i)) - off))*pos(delta)
   e = e + off*ob%e
   if (present(limits)) e = e + sgn*indicator([sgn*ob%e <= sgn*lim])
   if (i == 1) then
      total = e
   else
      total = total + e
   end if
end do
if (any_min .and. .not. any_max) then
   if (.not. total%is_convex()) call raise_error(cvf_value_error, &
      'Scalarized objective is not convex.')
   o = minimize(total)
else if (any_max .and. .not. any_min) then
   if (.not. total%is_concave()) call raise_error(cvf_value_error, &
      'Scalarized objective is not concave.')
   o = maximize(total)
else if (total%is_convex()) then
   o = minimize(total)
else if (total%is_concave()) then
   o = maximize(total)
else
   call raise_error(cvf_value_error, 'Scalarized objective is neither convex nor concave.')
end if
end function targets_and_priorities

! ================================ indicator ==============================================

recursive subroutine init_atoms()
type(atom_rules) :: r
if (k_ind > 0) return
r = atom_rules()
r%name = 'indicator'
r%atom_convex => always
r%atom_concave => never
r%incr => ind_mono
r%decr => ind_mono
r%sign => nonneg_sign
r%numeric => ind_numeric
k_ind = register_atom(r)
call register_canon(k_ind, cone=ind_canon)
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

!> cvxpy's indicator is convex whatever its constraints; the core's composition rule is
!> satisfied by declaring it increasing and decreasing in every argument (an argument that
!> is neither convex nor concave still makes it non-DCP)
recursive logical function ind_mono(id, i)
integer, intent(in) :: id, i
ind_mono = .true.
if (.false.) ind_mono = id > 0 .or. i > 0
end function ind_mono

recursive subroutine nonneg_sign(id, nn, np)
integer, intent(in) :: id
logical, intent(out) :: nn, np
nn = .true.
np = .false.
if (.false.) nn = id > 0
end subroutine nonneg_sign

!> the indicator of the constraints: 0 where they hold (each residual <= err_tol, default
!> 1e-3), +inf elsewhere.  The node's arguments are the arguments of the constraints in
!> order; ipar = [n, (kind, nargs, rows, cols, axis, nalpha) per constraint],
!> rpar = [err_tol, the PowCone3D exponents]
recursive type(expr) function indicator(constraints, err_tol) result(e)
type(constraint), intent(in) :: constraints(:)
real(kind=dp), intent(in), optional :: err_tol
integer, allocatable :: args(:), ip(:)
real(kind=dp), allocatable :: rp(:)
integer :: i, cid, na
call init_atoms()
allocate (args(0), ip(1 + nfield*size(constraints)), rp(1))
rp(1) = 1.0e-3_dp
if (present(err_tol)) rp(1) = err_tol
ip(1) = size(constraints)
do i = 1, size(constraints)
   cid = constraints(i)%id
   args = [args, cpool(cid)%args]
   na = 0
   if (allocated(cpool(cid)%alpha)) then
      na = size(cpool(cid)%alpha)
      rp = [rp, cpool(cid)%alpha]
   end if
   ip(2 + nfield*(i - 1):1 + nfield*i) = [cpool(cid)%kind, size(cpool(cid)%args), &
      cpool(cid)%rows, cpool(cid)%cols, cpool(cid)%axis, na]
end do
e%id = new_node(k_ind, 1, 1, args=args, ipar=ip, rpar=rp)
end function indicator

!> cvxpy's indicator_canon: 0, with the constraints (on the canonicalized arguments)
recursive subroutine ind_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
integer, allocatable :: ip(:)
real(kind=dp), allocatable :: rp(:)
integer :: i, n, a0, r0, f(nfield)
ip = pool(id)%ipar
rp = pool(id)%rpar
n = ip(1)
allocate (cons(n))
a0 = 0
r0 = 1
do i = 1, n
   f = ip(2 + nfield*(i - 1):1 + nfield*i)
   if (f(6) > 0) then
      cons(i) = new_constraint(f(1), args(a0+1:a0+f(2))%id, f(3), f(4), axis=f(5), &
         alpha=rp(r0+1:r0+f(6)))
   else
      cons(i) = new_constraint(f(1), args(a0+1:a0+f(2))%id, f(3), f(4), axis=f(5))
   end if
   a0 = a0 + f(2)
   r0 = r0 + f(6)
end do
out = constant(0.0_dp)
end subroutine ind_canon

recursive function ind_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
integer, allocatable :: ip(:)
real(kind=dp), allocatable :: rp(:)
integer :: i, n, a0, r0, f(nfield)
real(kind=dp) :: res
ip = pool(id)%ipar
rp = pool(id)%rpar
n = ip(1)
allocate (v(1, 1))
v = 0.0_dp
a0 = 0
r0 = 1
do i = 1, n
   f = ip(2 + nfield*(i - 1):1 + nfield*i)
   res = residual(f(1), vals(a0+1:a0+f(2)), f(5), rp(r0+1:r0+f(6)))
   if (.not. (res <= rp(1))) v = pos_inf()
   a0 = a0 + f(2)
   r0 = r0 + f(6)
end do
end function ind_numeric

!> largest residual of a constraint of the given kind at the values of its arguments
!> (cvxpy's Constraint.residual; ExpCone and PowCone3D: the violation of their defining
!> inequalities, not cvxpy's distance to the cone)
recursive real(kind=dp) function residual(kind, v, axis, alpha) result(r)
integer, intent(in) :: kind, axis
type(dense_array), intent(in) :: v(:)
real(kind=dp), intent(in) :: alpha(:)
real(kind=dp), allocatable :: x(:, :), t(:), w(:), q(:, :)
real(kind=dp) :: nx, tt, p
integer :: j
select case (kind)
case (c_zero)
   r = maxval(abs(v(1)%a))
case (c_nonneg)
   r = maxval(max(-v(1)%a, 0.0_dp))
case (c_nonpos)
   r = maxval(max(v(1)%a, 0.0_dp))
case (c_equality)
   r = maxval(abs(bdiff(v(1)%a, v(2)%a)))
case (c_inequality)
   r = maxval(max(bdiff(v(1)%a, v(2)%a), 0.0_dp))
case (c_soc)
   t = reshape(v(1)%a, [size(v(1)%a)])
   x = v(2)%a
   if (axis == 1) x = transpose(x)
   if (size(t) == 1) x = reshape(x, [size(x), 1])
   r = 0.0_dp
   do j = 1, size(t)
      nx = norm2(x(:, j))
      tt = t(j)
      if (nx <= tt) then
         p = 0.0_dp
      else if (nx <= -tt) then
         p = sqrt(nx**2 + tt**2)
      else
         ! distance to the projection 0.5 (1 + t/|x|) (|x|, x)
         p = sqrt(2.0_dp)*0.5_dp*abs(nx - tt)
      end if
      r = max(r, p)
   end do
case (c_psd)
   x = 0.5_dp*(v(1)%a + transpose(v(1)%a))
   allocate (w(size(x, 1)), q(size(x, 1), size(x, 1)))
   call eigh(x, w, q)
   r = max(-minval(w), 0.0_dp)
case (c_exp)
   r = exp_residual(vecf(v(1)%a), vecf(v(2)%a), vecf(v(3)%a))
case (c_pow3d)
   r = pow_residual(vecf(v(1)%a), vecf(v(2)%a), vecf(v(3)%a), alpha)
case default
   r = pos_inf()
end select
end function residual

!> a - b with a scalar (1 x 1) operand broadcast
recursive function bdiff(a, b) result(d)
real(kind=dp), intent(in) :: a(:, :), b(:, :)
real(kind=dp), allocatable :: d(:, :)
if (size(a) == 1) then
   d = a(1, 1) - b
else if (size(b) == 1) then
   d = a - b(1, 1)
else
   d = a - b
end if
end function bdiff

!> violation of y exp(x/y) <= z, y > 0 (or x <= 0, y = 0, z >= 0)
recursive real(kind=dp) function exp_residual(x, y, z) result(r)
real(kind=dp), intent(in) :: x(:), y(:), z(:)
integer :: k
r = 0.0_dp
do k = 1, size(x)
   if (y(k) > 0.0_dp) then
      r = max(r, y(k)*exp(x(k)/y(k)) - z(k))
   else
      r = max(r, -y(k), x(k), -z(k))
   end if
end do
end function exp_residual

!> violation of x^a y^(1-a) >= |z|, x, y >= 0
recursive real(kind=dp) function pow_residual(x, y, z, alpha) result(r)
real(kind=dp), intent(in) :: x(:), y(:), z(:), alpha(:)
real(kind=dp) :: a
integer :: k
r = 0.0_dp
do k = 1, size(x)
   a = alpha(min(k, size(alpha)))
   r = max(r, -x(k), -y(k))
   if (x(k) >= 0.0_dp .and. y(k) >= 0.0_dp) r = max(r, abs(z(k)) - x(k)**a*y(k)**(1.0_dp - a))
end do
end function pow_residual

end module cvf_transforms
