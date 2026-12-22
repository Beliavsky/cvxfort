!> Disciplined quasiconvex programming: the quasiconvexity analysis (is_quasiconvex,
!> is_quasiconcave and the DQCP composition rule), and the reduction of a DQCP problem to a
!> one-parameter family of DCP feasibility problems solved by bisection.  Translated from
!> cvxpy atoms/atom.py (is_quasiconvex, is_quasiconcave), the is_atom_quasi* methods of the
!> atoms (binary_operators.py, ceil.py, sign.py, ...), constraints (is_dqcp),
!> reductions/dqcp2dcp/{dqcp2dcp.py,inverse.py,sets.py,tighten.py}.  The bisection itself
!> (reductions/solvers/bisection.py) is in cvf_bisection, a submodule of cvf_problem.
!>
!> Dqcp2Dcp canonicalizes "objective <= t" and every constraint: monotone real functions are
!> inverted, maximum / minimum are split, and a quasiconvex (quasiconcave) atom is replaced
!> by its sublevel (superlevel) set at level t.  Some sets depend on the value of t in a way
!> that is not DCP-representable for all t (dist_ratio, length, sign): they are "lazy"
!> constraints (type lazy_con) built by lower_lazy when t has a value.
!>
!> Deviations: arguments of a quasiconvex atom that are convex (concave) but not affine are
!> replaced by a new variable v with arg <= v (v <= arg) carrying the sign of the argument
!> (cvxpy canonicalizes them with the Dcp2Cone graph implementations to the same effect);
!> constraints that are DCP are kept as they are (canonicalized later by the DCP solve);
!> a zero-valued side that is already a constant is not short-circuited again (cvxpy
!> recurses forever on e.g. 0 <= x*y).
module cvf_dqcp
use cvf_kinds, only: dp, nan, raise_error, cvf_value_error, cvf_type_error, &
   cvf_not_implemented, pos_inf, neg_inf
use cvf_expression
use cvf_atoms_affine
use cvf_constraint
use cvf_atoms_exp, only: exp, log
use cvf_atoms_power, only: power, inv_pos
use cvf_atoms_quad, only: sum_squares
use cvf_atoms_dqcp, only: ceil, floor, atom_eval_tol
implicit none
private

public :: is_quasiconvex, is_quasiconcave, is_quasilinear, is_dqcp, con_is_dqcp, &
   is_quasiconvex_id, is_quasiconcave_id, dqcp2dcp, lower_lazy, tighten_lower, &
   tighten_upper, dqcp_error

character(len=*), parameter :: dqcp_error = 'The problem is not DQCP.'

! kinds of lazy constraints
integer, parameter :: lz_dist_ratio = 1, lz_length = 2, lz_sign_sub = 3, lz_sign_sup = 4
! tighten functions (tighten.py)
integer, parameter, public :: tighten_none = 0, tighten_integer = 1, tighten_nonneg = 2, &
   tighten_nonpos = 3

!> a constraint whose form depends on the value of t (cvxpy's callable constraints)
type, public :: lazy_con
   integer :: kind = 0
   integer :: x = 0      !< the argument (expression id)
   integer :: t = 0      !< the level (expression id)
   integer :: a = 0, b = 0  !< dist_ratio: the constants a and b (expression ids)
end type lazy_con

!> a list of constraints: real ones, lazy ones and a False flag (a constraint that cannot
!> hold, cvxpy's False)
type, public :: con_list
   type(constraint), allocatable :: cons(:)
   type(lazy_con), allocatable :: lazy(:)
   logical :: infeasible = .false.
end type con_list

!> cvxpy's BisectionData: the feasibility problem (the constraints alone), the problem with
!> objective <= t, the parameter t and the tighten functions
type, public :: bisection_data
   type(con_list) :: feas
   type(con_list) :: param
   type(expr) :: t
   integer :: tighten = tighten_none
end type bisection_data

integer, allocatable, save :: m_qcvx(:), m_qccv(:)
integer, save :: depth = 0

interface is_dqcp
   module procedure is_dqcp_e
end interface is_dqcp

contains

! ================================ quasiconvexity =========================================

recursive subroutine enter()
depth = depth + 1
if (depth > 1) return
if (allocated(m_qcvx)) deallocate (m_qcvx, m_qccv)
allocate (m_qcvx(npool), m_qccv(npool))
m_qcvx = -1
m_qccv = -1
end subroutine enter

recursive subroutine leave()
depth = depth - 1
end subroutine leave

recursive logical function is_quasiconvex_id(id) result(res)
integer, intent(in) :: id
call enter()
res = qcvx(id)
call leave()
end function is_quasiconvex_id

recursive logical function is_quasiconcave_id(id) result(res)
integer, intent(in) :: id
call enter()
res = qccv(id)
call leave()
end function is_quasiconcave_id

recursive logical function is_quasiconvex(e)
type(expr), intent(in) :: e
is_quasiconvex = is_quasiconvex_id(e%id)
end function is_quasiconvex

recursive logical function is_quasiconcave(e)
type(expr), intent(in) :: e
is_quasiconcave = is_quasiconcave_id(e%id)
end function is_quasiconcave

recursive logical function is_quasilinear(e)
type(expr), intent(in) :: e
is_quasilinear = is_quasiconvex_id(e%id) .and. is_quasiconcave_id(e%id)
end function is_quasilinear

!> cvxpy's Expression.is_dqcp: quasiconvex or quasiconcave
recursive logical function is_dqcp_e(e) result(res)
type(expr), intent(in) :: e
res = is_quasiconvex_id(e%id) .or. is_quasiconcave_id(e%id)
end function is_dqcp_e

!> the name of a registered atom ('' for the core kinds)
recursive function atom_name(id) result(s)
integer, intent(in) :: id
character(len=:), allocatable :: s
if (pool(id)%kind >= k_first_atom) then
   s = trim(atom_table(pool(id)%kind - k_first_atom + 1)%name)
else
   s = ''
end if
end function atom_name

!> indices of the non-constant arguments (cvxpy's _non_const_idx)
recursive function non_const_idx(id) result(idx)
integer, intent(in) :: id
integer, allocatable :: idx(:)
integer :: i
allocate (idx(0))
do i = 1, size(pool(id)%args)
   if (.not. is_constant_id(pool(id)%args(i))) idx = [idx, i]
end do
end function non_const_idx

!> cvxpy's Atom._is_real: scalar with exactly one non-constant argument, a scalar
recursive logical function is_real(id) result(res)
integer, intent(in) :: id
integer, allocatable :: nc(:)
nc = non_const_idx(id)
res = is_scalar_id(id) .and. size(nc) == 1
if (res) res = is_scalar_id(pool(id)%args(nc(1)))
end function is_real

!> the DQCP composition rule (cvxpy's Atom.is_quasiconvex)
recursive logical function qcvx(id) result(res)
integer, intent(in) :: id
integer, allocatable :: nc(:)
integer :: i, a
character(len=:), allocatable :: name
if (id <= size(m_qcvx)) then
   if (m_qcvx(id) >= 0) then
      res = m_qcvx(id) == 1
      return
   end if
end if
name = atom_name(id)
if (is_convex_id(id)) then
   res = .true.
else if (name == 'maximum' .or. name == 'max') then
   res = .true.
   do i = 1, size(pool(id)%args)
      if (.not. qcvx(pool(id)%args(i))) res = .false.
   end do
else
   nc = non_const_idx(id)
   res = .false.
   if (is_real(id) .and. is_incr_id(id, nc(1))) then
      res = qcvx(pool(id)%args(nc(1)))
   else if (is_real(id) .and. is_decr_id(id, nc(1))) then
      res = qccv(pool(id)%args(nc(1)))
   else if (atom_qcvx(id)) then
      res = .true.
      do i = 1, size(pool(id)%args)
         a = pool(id)%args(i)
         if (is_affine_id(a)) cycle
         if (is_convex_id(a) .and. is_incr_id(id, i)) cycle
         if (is_concave_id(a) .and. is_decr_id(id, i)) cycle
         res = .false.
         exit
      end do
   end if
end if
if (id <= size(m_qcvx)) m_qcvx(id) = merge(1, 0, res)
end function qcvx

recursive logical function qccv(id) result(res)
integer, intent(in) :: id
integer, allocatable :: nc(:)
integer :: i, a
character(len=:), allocatable :: name
if (id <= size(m_qccv)) then
   if (m_qccv(id) >= 0) then
      res = m_qccv(id) == 1
      return
   end if
end if
name = atom_name(id)
if (is_concave_id(id)) then
   res = .true.
else if (name == 'minimum' .or. name == 'min') then
   res = .true.
   do i = 1, size(pool(id)%args)
      if (.not. qccv(pool(id)%args(i))) res = .false.
   end do
else
   nc = non_const_idx(id)
   res = .false.
   if (is_real(id) .and. is_incr_id(id, nc(1))) then
      res = qccv(pool(id)%args(nc(1)))
   else if (is_real(id) .and. is_decr_id(id, nc(1))) then
      res = qcvx(pool(id)%args(nc(1)))
   else if (atom_qccv(id)) then
      res = .true.
      do i = 1, size(pool(id)%args)
         a = pool(id)%args(i)
         if (is_affine_id(a)) cycle
         if (is_concave_id(a) .and. is_incr_id(id, i)) cycle
         if (is_convex_id(a) .and. is_decr_id(id, i)) cycle
         res = .false.
         exit
      end do
   end if
end if
if (id <= size(m_qccv)) m_qccv(id) = merge(1, 0, res)
end function qccv

!> is_atom_quasiconvex (default: is_atom_convex)
recursive logical function atom_qcvx(id) result(res)
integer, intent(in) :: id
integer :: a1, a2
select case (pool(id)%kind)
case (k_multiply)
   a1 = pool(id)%args(1)
   a2 = pool(id)%args(2)
   res = is_constant_id(a1) .or. is_constant_id(a2) .or. &
      (is_nonneg_id(a1) .and. is_nonpos_id(a2)) .or. (is_nonpos_id(a1) .and. is_nonneg_id(a2))
case (k_div)
   a2 = pool(id)%args(2)
   res = is_nonneg_id(a2) .or. is_nonpos_id(a2)
case default
   select case (atom_name(id))
   case ('ceil', 'floor', 'length', 'dist_ratio', 'gen_lambda_max', 'condition_number')
      res = .true.
   case ('sign')
      res = is_scalar_id(pool(id)%args(1))
   case default
      res = is_atom_convex_id(id)
   end select
end select
end function atom_qcvx

!> is_atom_quasiconcave (default: is_atom_concave)
recursive logical function atom_qccv(id) result(res)
integer, intent(in) :: id
integer :: a1, a2
select case (pool(id)%kind)
case (k_multiply)
   a1 = pool(id)%args(1)
   a2 = pool(id)%args(2)
   res = is_constant_id(a1) .or. is_constant_id(a2) .or. &
      (is_nonneg_id(a1) .and. is_nonneg_id(a2)) .or. (is_nonpos_id(a1) .and. is_nonpos_id(a2))
case (k_div)
   a2 = pool(id)%args(2)
   res = is_nonneg_id(a2) .or. is_nonpos_id(a2)
case default
   select case (atom_name(id))
   case ('ceil', 'floor')
      res = .true.
   case ('sign')
      res = is_scalar_id(pool(id)%args(1))
   case default
      res = is_atom_concave_id(id)
   end select
end select
end function atom_qccv

!> cvxpy's Constraint.is_dqcp: NonPos of a quasiconvex, NonNeg of a quasiconcave expression,
!> Inequality DCP or quasiconvex <= constant or constant <= quasiconcave; others: is_dcp
recursive logical function con_is_dqcp(c) result(res)
type(constraint), intent(in) :: c
integer, allocatable :: a(:)
a = cpool(c%id)%args
select case (cpool(c%id)%kind)
case (c_nonpos)
   res = is_quasiconvex_id(a(1))
case (c_nonneg)
   res = is_quasiconcave_id(a(1))
case (c_inequality)
   res = con_is_dcp(c)
   if (.not. res) res = (is_quasiconvex_id(a(1)) .and. is_constant_id(a(2))) .or. &
      (is_constant_id(a(1)) .and. is_quasiconcave_id(a(2)))
case default
   res = con_is_dcp(c)
end select
end function con_is_dqcp

! ================================ Dqcp2Dcp ===============================================

!> reduce the problem minimize obj subject to cons (a DQCP problem with a quasiconvex
!> objective) to bisection data: the feasibility constraints and the constraints of
!> objective <= t
recursive subroutine dqcp2dcp(obj, cons, bd, stat, errmsg)
type(expr), intent(in) :: obj
type(constraint), intent(in) :: cons(:)
type(bisection_data), intent(out) :: bd
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
type(con_list) :: cl
integer :: i, st
character(len=:), allocatable :: msg
if (present(stat)) stat = 0
st = 0
allocate (cl%cons(0), cl%lazy(0))
do i = 1, size(cons)
   call canon_constraint(cons(i), cl, st, msg)
   if (st /= 0) then
      call raise_error(st, msg, stat, errmsg)
      return
   end if
end do
bd%feas = cl
if (is_nonneg_id(obj%id)) then
   bd%t = parameter(nonneg=.true.)
else if (is_nonpos_id(obj%id)) then
   bd%t = parameter(nonpos=.true.)
else
   bd%t = parameter()
end if
call canon_ineq(obj, bd%t, cl, st, msg)
if (st /= 0) then
   call raise_error(st, msg, stat, errmsg)
   return
end if
bd%param = cl
! tighten.py
select case (atom_name(obj%id))
case ('ceil', 'floor', 'length')
   bd%tighten = tighten_integer
case default
   if (is_nonneg_id(obj%id)) then
      bd%tighten = tighten_nonneg
   else if (is_nonpos_id(obj%id)) then
      bd%tighten = tighten_nonpos
   else
      bd%tighten = tighten_none
   end if
end select
end subroutine dqcp2dcp

!> t infeasible implies tighten_lower(t) infeasible (tighten.py, first function)
recursive real(kind=dp) function tighten_lower(kind, t) result(r)
integer, intent(in) :: kind
real(kind=dp), intent(in) :: t
select case (kind)
case (tighten_integer)
   r = real(ceiling(t), dp)
case (tighten_nonneg)
   r = max(t, 0.0_dp)
case default
   r = t
end select
end function tighten_lower

!> t feasible implies tighten_upper(t) feasible
recursive real(kind=dp) function tighten_upper(kind, t) result(r)
integer, intent(in) :: kind
real(kind=dp), intent(in) :: t
select case (kind)
case (tighten_integer)
   r = real(floor(t), dp)
case (tighten_nonpos)
   r = min(t, 0.0_dp)
case default
   r = t
end select
end function tighten_upper

recursive subroutine add_con(cl, c)
type(con_list), intent(inout) :: cl
type(constraint), intent(in) :: c
cl%cons = [cl%cons, c]
end subroutine add_con

recursive subroutine add_lazy(cl, kind, x, t, a, b)
type(con_list), intent(inout) :: cl
integer, intent(in) :: kind, x, t
integer, intent(in), optional :: a, b
type(lazy_con) :: z
z%kind = kind
z%x = x
z%t = t
if (present(a)) z%a = a
if (present(b)) z%b = b
cl%lazy = [cl%lazy, z]
end subroutine add_lazy

!> cvxpy's _canonicalize_constraint for a constraint of the problem
recursive subroutine canon_constraint(c, cl, st, msg)
type(constraint), intent(in) :: c
type(con_list), intent(inout) :: cl
integer, intent(inout) :: st
character(len=:), allocatable, intent(inout) :: msg
type(expr) :: l, r
if (con_is_dcp(c)) then
   call add_con(cl, c)
   return
end if
if (cpool(c%id)%kind /= c_inequality) then
   st = cvf_type_error
   msg = dqcp_error//' Only inequality constraints may be quasiconvex.'
   return
end if
l%id = cpool(c%id)%args(1)
r%id = cpool(c%id)%args(2)
call canon_ineq(l, r, cl, st, msg)
end subroutine canon_constraint

!> all entries of a constant side equal to v (cvxpy compares the values of both sides)
recursive logical function side_all(e, v) result(res)
type(expr), intent(in) :: e
real(kind=dp), intent(in) :: v
res = .false.
if (is_constant_id(e%id)) res = all(evaluate(e%id) == v)
end function side_all

recursive logical function side_any(e, v) result(res)
type(expr), intent(in) :: e
real(kind=dp), intent(in) :: v
res = .false.
if (is_constant_id(e%id)) res = any(evaluate(e%id) == v)
end function side_any

!> zero-valued (cvxpy's is_zero: nonnegative and nonpositive)
recursive logical function is_zero_id(id)
integer, intent(in) :: id
is_zero_id = is_nonneg_id(id) .and. is_nonpos_id(id)
end function is_zero_id

!> cvxpy's _canonicalize_constraint for lhs <= rhs
recursive subroutine canon_ineq(lhs, rhs, cl, st, msg)
type(expr), intent(in) :: lhs, rhs
type(con_list), intent(inout) :: cl
integer, intent(inout) :: st
character(len=:), allocatable, intent(inout) :: msg
type(constraint) :: c
type(expr) :: e, r2, node
integer, allocatable :: nc(:)
integer :: i, idx
character(len=:), allocatable :: name
if (st /= 0) return
c = inequality(lhs, rhs)
if (con_is_dcp(c)) then
   call add_con(cl, c)
   return
end if
! inverses can give +-infinity
if (side_all(lhs, neg_inf()) .or. side_all(rhs, pos_inf())) return
if (side_any(lhs, pos_inf()) .or. side_any(rhs, neg_inf())) then
   cl%infeasible = .true.
   return
end if
if (is_zero_id(lhs%id) .and. pool(lhs%id)%kind /= k_constant) then
   call canon_ineq(constant(0.0_dp), rhs, cl, st, msg)
   return
end if
if (is_zero_id(rhs%id) .and. pool(rhs%id)%kind /= k_constant) then
   call canon_ineq(lhs, constant(0.0_dp), cl, st, msg)
   return
end if
if (is_quasiconvex_id(lhs%id) .and. .not. is_convex_id(lhs%id)) then
   ! quasiconvex <= constant
   if (.not. is_constant_id(rhs%id)) then
      st = cvf_type_error
      msg = dqcp_error//' A quasiconvex expression must be bounded by a constant.'
      return
   end if
   name = atom_name(lhs%id)
   if (invertible(lhs%id)) then
      call inverse(lhs%id, rhs, r2, st, msg)
      if (st /= 0) return
      nc = non_const_idx(lhs%id)
      idx = nc(1)
      e%id = pool(lhs%id)%args(idx)
      if (is_incr_id(lhs%id, idx)) then
         call canon_ineq(e, r2, cl, st, msg)
      else
         call canon_ineq(r2, e, cl, st, msg)
      end if
   else if (name == 'maximum' .or. name == 'max') then
      do i = 1, size(pool(lhs%id)%args)
         e%id = pool(lhs%id)%args(i)
         call canon_ineq(e, rhs, cl, st, msg)
      end do
   else
      call canon_args(lhs%id, node, cl, st, msg)
      if (st /= 0) return
      call sublevel(node, rhs, cl, st, msg)
   end if
   return
end if
! constant <= quasiconcave
if (.not. (is_quasiconcave_id(rhs%id) .and. is_constant_id(lhs%id))) then
   st = cvf_type_error
   msg = dqcp_error//' A quasiconcave expression must be bounded by a constant.'
   return
end if
name = atom_name(rhs%id)
if (invertible(rhs%id)) then
   call inverse(rhs%id, lhs, r2, st, msg)
   if (st /= 0) return
   nc = non_const_idx(rhs%id)
   idx = nc(1)
   e%id = pool(rhs%id)%args(idx)
   if (is_incr_id(rhs%id, idx)) then
      call canon_ineq(r2, e, cl, st, msg)
   else
      call canon_ineq(e, r2, cl, st, msg)
   end if
else if (name == 'minimum' .or. name == 'min') then
   do i = 1, size(pool(rhs%id)%args)
      e%id = pool(rhs%id)%args(i)
      call canon_ineq(lhs, e, cl, st, msg)
   end do
else
   call canon_args(rhs%id, node, cl, st, msg)
   if (st /= 0) return
   call superlevel(node, lhs, cl, st, msg)
end if
end subroutine canon_ineq

!> the atom with its arguments made affine: a convex (concave) argument is replaced by a new
!> variable v, with arg <= v (v <= arg), that keeps the sign of the argument
recursive subroutine canon_args(id, node, cl, st, msg)
integer, intent(in) :: id
type(expr), intent(out) :: node
type(con_list), intent(inout) :: cl
integer, intent(inout) :: st
character(len=:), allocatable, intent(inout) :: msg
integer, allocatable :: aid(:), newargs(:)
type(expr) :: a, v
logical :: nn, np
integer :: i
aid = pool(id)%args
newargs = aid
do i = 1, size(aid)
   a%id = aid(i)
   if (is_affine_id(a%id)) cycle
   nn = is_nonneg_id(a%id)
   np = is_nonpos_id(a%id) .and. .not. nn
   v = variable(nrows(a), ncols(a), nonneg=nn, nonpos=np)
   if (is_convex_id(a%id)) then
      call add_con(cl, a <= v)
   else if (is_concave_id(a%id)) then
      call add_con(cl, v <= a)
   else
      st = cvf_type_error
      msg = dqcp_error//' The arguments of a quasiconvex atom must be DCP.'
      return
   end if
   newargs(i) = v%id
end do
node%id = copy_with_args(id, newargs)
end subroutine canon_args

!> cvxpy's inverse.invertible
recursive logical function invertible(id) result(res)
integer, intent(in) :: id
select case (pool(id)%kind)
case (k_multiply, k_div, k_add)
   res = size(non_const_idx(id)) == 1
case (k_sum, k_cumsum)
   res = is_real(id)
case (k_neg)
   res = .true.
case default
   select case (atom_name(id))
   case ('ceil', 'floor', 'exp', 'log', 'log1p', 'logistic', 'power', 'abs')
      res = .true.
   case default
      res = .false.
   end select
end select
end function invertible

!> cvxpy's inverse.inverse(expr)(t): the (extended-value) inverse of a monotone function
recursive subroutine inverse(id, t, out, st, msg)
integer, intent(in) :: id
type(expr), intent(in) :: t
type(expr), intent(out) :: out
integer, intent(inout) :: st
character(len=:), allocatable, intent(inout) :: msg
type(expr) :: c, a
real(kind=dp) :: p
integer :: i
select case (pool(id)%kind)
case (k_neg)
   out = -t
case (k_multiply)
   c%id = const_arg(id)
   out = t/c
case (k_div)
   if (is_constant_id(pool(id)%args(1))) then
      c%id = pool(id)%args(1)
      out = c/t
   else
      c%id = pool(id)%args(2)
      out = c*t
   end if
case (k_add)
   out = t
   do i = 1, size(pool(id)%args)
      if (is_constant_id(pool(id)%args(i))) out = out - expr_of(pool(id)%args(i))
   end do
case (k_sum, k_cumsum)
   out = t
case default
   select case (atom_name(id))
   case ('ceil')
      out = floor(t)
   case ('floor')
      out = ceil(t)
   case ('exp')
      if (is_nonneg_id(t%id)) then
         out = log(t)
      else
         out = constant(neg_inf())
      end if
   case ('log')
      out = exp(t)
   case ('log1p')
      out = exp(t) - 1.0_dp
   case ('logistic')
      if (is_nonneg_id(t%id)) then
         out = log(exp(t) - 1.0_dp)
      else
         out = constant(neg_inf())
      end if
   case ('power')
      p = pool(id)%rpar(2)
      if (p == 1.0_dp) then
         out = t
      else if (is_nonneg_id(t%id)) then
         out = power(t, 1.0_dp/p)
      else if (p > 0.0_dp) then
         out = constant(neg_inf())
      else
         out = constant(pos_inf())
      end if
   case ('abs')
      a%id = pool(id)%args(1)
      if (is_nonneg_id(a%id)) then
         out = t
      else if (is_nonpos_id(a%id)) then
         out = -t
      else
         st = cvf_value_error
         msg = 'Sign of argument must be known.'
      end if
   case default
      st = cvf_value_error
      msg = 'inverse: not invertible'
   end select
end select
end subroutine inverse

recursive integer function const_arg(id) result(a)
integer, intent(in) :: id
if (is_constant_id(pool(id)%args(1))) then
   a = pool(id)%args(1)
else
   a = pool(id)%args(2)
end if
end function const_arg

!> sublevel set {x : f(x) <= t} of a quasiconvex atom with affine arguments (sets.py)
recursive subroutine sublevel(node, t, cl, st, msg)
type(expr), intent(in) :: node, t
type(con_list), intent(inout) :: cl
integer, intent(inout) :: st
character(len=:), allocatable, intent(inout) :: msg
type(expr) :: x, y, a, b, u, pu, put
integer :: id, n, k
id = node%id
select case (pool(id)%kind)
case (k_multiply)
   x%id = pool(id)%args(1)
   y%id = pool(id)%args(2)
   if (is_nonneg_id(x%id) .and. is_nonpos_id(y%id)) then
      call add_con(cl, y <= t*inv_pos(x))
   else if (is_nonpos_id(x%id) .and. is_nonneg_id(y%id)) then
      call add_con(cl, x <= t*inv_pos(y))
   else
      st = cvf_value_error
      msg = 'Incorrect signs.'
   end if
case (k_div)
   x%id = pool(id)%args(1)
   y%id = pool(id)%args(2)
   if (is_nonneg_id(y%id)) then
      call add_con(cl, x <= t*y)
   else if (is_nonpos_id(y%id)) then
      call add_con(cl, x >= t*y)
   else
      st = cvf_value_error
      msg = 'The denominator''s sign must be known.'
   end if
case default
   x%id = pool(id)%args(1)
   select case (atom_name(id))
   case ('length')
      if (pool(t%id)%kind == k_parameter) then
         call add_lazy(cl, lz_length, x%id, t%id)
      else
         k = int(floor_tol(value_scalar(t)))
         n = nsize(x)
         if (k < 0) k = 0
         if (k < n) call add_con(cl, slice(vec(x), k + 1, n) == 0.0_dp)
      end if
   case ('sign')
      call add_lazy(cl, lz_sign_sub, x%id, t%id)
   case ('dist_ratio')
      call add_lazy(cl, lz_dist_ratio, x%id, t%id, pool(id)%args(2), pool(id)%args(3))
   case ('gen_lambda_max')
      a = x
      b%id = pool(id)%args(2)
      call add_con(cl, a == transpose(a))
      call add_con(cl, psd(b))
      call add_con(cl, psd(t*b - a))
   case ('condition_number')
      a = x
      n = nrows(a)
      u = variable(pos=.true.)
      put = promote(u*t, n, 1)
      pu = promote(u, n, 1)
      if (n > 1) call add_con(cl, upper_tri(a) == upper_tri(transpose(a)))
      call add_con(cl, psd(a))
      call add_con(cl, psd(a - diag(pu)))
      call add_con(cl, psd(diag(put) - a))
   case default
      st = cvf_not_implemented
      msg = 'The '//kind_name(pool(id)%kind)//' atom is not yet supported in DQCP.'
   end select
end select
end subroutine sublevel

!> superlevel set {x : f(x) >= t} of a quasiconcave atom with affine arguments
recursive subroutine superlevel(node, t, cl, st, msg)
type(expr), intent(in) :: node, t
type(con_list), intent(inout) :: cl
integer, intent(inout) :: st
character(len=:), allocatable, intent(inout) :: msg
type(expr) :: x, y
integer :: id
id = node%id
select case (pool(id)%kind)
case (k_multiply)
   x%id = pool(id)%args(1)
   y%id = pool(id)%args(2)
   if (is_nonneg_id(x%id) .and. is_nonneg_id(y%id)) then
      call add_con(cl, x >= t*inv_pos(y))
   else if (is_nonpos_id(x%id) .and. is_nonpos_id(y%id)) then
      call add_con(cl, -x >= t*inv_pos(-y))
   else
      st = cvf_value_error
      msg = 'Incorrect signs.'
   end if
case (k_div)
   x%id = pool(id)%args(1)
   y%id = pool(id)%args(2)
   if (is_nonneg_id(y%id)) then
      call add_con(cl, x >= t*y)
   else if (is_nonpos_id(y%id)) then
      call add_con(cl, x <= t*y)
   else
      st = cvf_value_error
      msg = 'The denominator''s sign must be known.'
   end if
case default
   x%id = pool(id)%args(1)
   select case (atom_name(id))
   case ('sign')
      call add_lazy(cl, lz_sign_sup, x%id, t%id)
   case default
      st = cvf_not_implemented
      msg = 'The '//kind_name(pool(id)%kind)//' atom is not yet supported in DQCP.'
   end select
end select
end subroutine superlevel

!> floor of a value rounded to 4 decimals (cvxpy's floor atom value)
recursive real(kind=dp) function floor_tol(v) result(r)
real(kind=dp), intent(in) :: v
r = real(floor(anint(v/atom_eval_tol)*atom_eval_tol), dp)
end function floor_tol

!> evaluate a lazy constraint for the current value of t: res = 1 (constraint c), 0 (no
!> constraint, cvxpy's True) or -1 (infeasible, cvxpy's False)
recursive subroutine lower_lazy(z, res, c)
type(lazy_con), intent(in) :: z
integer, intent(out) :: res
type(constraint), intent(out) :: c
type(expr) :: x
real(kind=dp) :: tv, tsq, cst
real(kind=dp), allocatable :: av(:), bv(:)
integer :: n, k
x%id = z%x
tv = value_scalar(expr_of(z%t))
res = -1
if (tv /= tv) return
select case (z%kind)
case (lz_dist_ratio)
   if (tv > 1.0_dp) return
   tsq = tv**2
   av = vecf(evaluate(z%a))
   bv = vecf(evaluate(z%b))
   cst = sum(av**2) - tsq*sum(bv**2)
   c = (1.0_dp - tsq)*sum_squares(x) - (constant(reshape(2.0_dp*(av - tsq*bv), &
      [1, size(av)])) .mm. vec(x)) + cst <= 0.0_dp
   res = 1
case (lz_length)
   n = nsize(x)
   if (tv < 0.0_dp) return
   if (tv >= real(n, dp)) then
      res = 0
      return
   end if
   k = int(floor_tol(tv))
   c = slice(vec(x), k + 1, n) == 0.0_dp
   res = 1
case (lz_sign_sub)
   if (tv >= 1.0_dp) then
      res = 0
   else if (tv >= -1.0_dp) then
      c = x <= 0.0_dp
      res = 1
   end if
case (lz_sign_sup)
   if (tv <= -1.0_dp) then
      res = 0
   else if (tv <= 1.0_dp) then
      c = x >= 0.0_dp
      res = 1
   end if
end select
end subroutine lower_lazy

end module cvf_dqcp
