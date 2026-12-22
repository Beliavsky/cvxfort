!> Problems: objectives (minimize, maximize), the problem type with solve, is_dcp and
!> get_problem_data, and the statuses of solutions.  Translated from cvxpy
!> problems/{problem,objective}.py, reductions/solution.py, reductions/solvers/constant_solver.py
!> and the result handling of solvers/conic_solvers/clarabel_conif.py.
!>
!> Parameters and DPP (problems/problem.py is_dpp and the problem cache, solving_chain.py):
!> the first solve (or get_problem_data) of a DPP problem canonicalizes it with symbolic
!> parameters and caches the result; later solves, after p%set_value, only re-apply the
!> parameter-to-data map (cvf_canon's apply_parameters).  A parametrized problem that is not
!> DPP is canonicalized again at every solve with the parameters' values, after cvxpy's
!> warning.  Problems with boolean or integer variables are solved by branch and bound over
!> Clarabel relaxations (cvf_branch_and_bound).
!>
!> Geometric programs (problem%solve(gp=.true.), cvf_dgp) and quasiconvex programs
!> (problem%solve(qcp=.true.), cvf_dqcp) are solved by the submodules cvf_problem_gp and
!> cvf_bisection (problem.py's gp and qcp branches, reductions/solvers/bisection.py).
!>
!>    type(expr) :: x
!>    type(problem) :: prob
!>    x = variable(3, nonneg=.true.)
!>    prob = problem(minimize(sum(x)), [sum(x) >= 1.0_dp])
!>    call prob%solve()
!>    print *, prob%status, prob%value, x%value_vec()
module cvf_problem
use, intrinsic :: iso_fortran_env, only: error_unit
use cvf_kinds, only: dp, nan, pos_inf, neg_inf, raise_error, cvf_value_error, &
   cvf_optimization_error, cvf_type_error, cvf_not_implemented
use cvf_expression
use cvf_constraint
use cvf_canon, only: problem_data, build_problem_data, recover_values, recover_duals, &
   clear_values, apply_parameters
use cvf_branch_and_bound, only: bnb_settings, bnb_result, branch_and_bound, bnb_optimal, &
   bnb_infeasible, bnb_unbounded, bnb_limit
use cvf_clarabel, only: clarabel_solve, clarabel_settings, clarabel_solution, &
   status_solved, status_primal_infeasible, status_dual_infeasible, status_almost_solved, &
   status_almost_primal_infeasible, status_almost_dual_infeasible, status_max_iterations, &
   status_max_time
implicit none
private

public :: objective, problem, minimize, maximize, problem_data, clarabel_settings, &
   bnb_settings

!> cvxpy's DPP_ERROR_MSG (reductions/solvers/solving_chain.py)
character(len=*), parameter, public :: dpp_warning = &
   'You are solving a parameterized problem that is not DPP. Because the problem is not '// &
   'DPP, subsequent solves will not be faster than the first one. For more information, '// &
   'see the documentation on Disciplined Parametrized Programming, at '// &
   'https://www.cvxpy.org/tutorial/dpp/index.html'

! cvxpy's status strings
character(len=*), parameter, public :: optimal = 'optimal'
character(len=*), parameter, public :: optimal_inaccurate = 'optimal_inaccurate'
character(len=*), parameter, public :: infeasible = 'infeasible'
character(len=*), parameter, public :: infeasible_inaccurate = 'infeasible_inaccurate'
character(len=*), parameter, public :: unbounded = 'unbounded'
character(len=*), parameter, public :: unbounded_inaccurate = 'unbounded_inaccurate'
character(len=*), parameter, public :: user_limit = 'user_limit'
character(len=*), parameter, public :: solver_error = 'solver_error'

real(kind=dp), parameter :: nan_init = 0.0_dp

!> an objective: minimize (sense = 1) or maximize (sense = -1) a scalar expression
type :: objective
   integer :: sense = 1
   type(expr) :: e
contains
   procedure :: value => objective_value
end type objective

!> an optimization problem
type :: problem
   type(objective) :: obj
   type(constraint), allocatable :: constraints(:)
   character(len=:), allocatable :: status   !< set by solve ('' before)
   real(kind=dp) :: value = 0.0_dp           !< optimal value (NaN before a solve)
   integer :: num_iters = 0                  !< solver iterations
   real(kind=dp) :: solve_time = 0.0_dp      !< solver time (s)
   integer :: bnb_nodes = 0                  !< mixed-integer: relaxations solved
   real(kind=dp) :: bnb_bound = nan_init     !< mixed-integer: bound on the optimal value
   ! cache of the canonicalized problem (cvxpy's Problem._cache with its ParamConeProg)
   type(problem_data), allocatable :: cache
   integer, allocatable :: cache_key(:)
   logical :: dpp_warned = .false.
   ! DGP (solve with gp=.true.): the log-log problem, cached (cvf_problem_gp)
   type(problem), allocatable :: gp_inner
   integer, allocatable :: gp_vmap(:, :), gp_pmap(:, :), gp_key(:)
contains
   procedure :: solve => problem_solve
   procedure :: is_dcp => problem_is_dcp
   procedure :: is_dpp => problem_is_dpp
   procedure :: is_dgp => problem_is_dgp
   procedure :: is_dqcp => problem_is_dqcp
   procedure :: is_mixed_integer => problem_is_mixed_integer
   procedure :: get_problem_data => problem_get_data
   procedure :: variables => problem_variables
   procedure :: parameters => problem_parameters
end type problem

interface problem
   module procedure new_problem
end interface problem

! implemented in the submodules cvf_problem_gp and cvf_bisection
interface
   !> cvxpy's Problem.is_dgp(dpp)
   recursive module logical function problem_is_dgp(self, dpp) result(res)
      class(problem), intent(in) :: self
      logical, intent(in), optional :: dpp
   end function problem_is_dgp
   !> cvxpy's Problem.is_dqcp
   recursive module logical function problem_is_dqcp(self) result(res)
      class(problem), intent(in) :: self
   end function problem_is_dqcp
   !> solve a DGP problem through its log-log DCP problem
   recursive module subroutine solve_gp(self, stat, verbose, settings, errmsg, enforce_dpp, &
      ignore_dpp)
      class(problem), intent(inout) :: self
      integer, intent(out), optional :: stat
      logical, intent(in), optional :: verbose
      type(clarabel_settings), intent(in), optional :: settings
      character(len=:), allocatable, intent(out), optional :: errmsg
      logical, intent(in), optional :: enforce_dpp, ignore_dpp
   end subroutine solve_gp
   !> solve a DQCP problem by bisection
   recursive module subroutine solve_qcp(self, stat, verbose, settings, errmsg, low, high, &
      eps, max_iters, max_iters_interval_search)
      class(problem), intent(inout) :: self
      integer, intent(out), optional :: stat
      logical, intent(in), optional :: verbose
      type(clarabel_settings), intent(in), optional :: settings
      character(len=:), allocatable, intent(out), optional :: errmsg
      real(kind=dp), intent(in), optional :: low, high, eps
      integer, intent(in), optional :: max_iters, max_iters_interval_search
   end subroutine solve_qcp
end interface

contains

recursive type(objective) function minimize(e) result(o)
type(expr), intent(in) :: e
if (nsize(e) /= 1) call raise_error(cvf_value_error, 'The objective must resolve to a scalar.')
o%sense = 1
o%e = e
end function minimize

recursive type(objective) function maximize(e) result(o)
type(expr), intent(in) :: e
if (nsize(e) /= 1) call raise_error(cvf_value_error, 'The objective must resolve to a scalar.')
o%sense = -1
o%e = e
end function maximize

recursive real(kind=dp) function objective_value(self) result(v)
class(objective), intent(in) :: self
v = value_scalar(self%e)
end function objective_value

!> problem(objective, constraints)
recursive type(problem) function new_problem(obj, constraints) result(p)
type(objective), intent(in) :: obj
type(constraint), intent(in), optional :: constraints(:)
p%obj = obj
if (present(constraints)) then
   p%constraints = constraints
else
   allocate (p%constraints(0))
end if
p%status = ''
p%value = nan()
end function new_problem

!> cvxpy's Problem.is_dcp(dpp): with dpp = .true. the DPP rules are enforced
recursive logical function problem_is_dcp(self, dpp) result(res)
class(problem), intent(in) :: self
logical, intent(in), optional :: dpp
integer :: i
logical :: prev
if (present(dpp)) then
   if (dpp) then
      prev = dpp_scope_active()
      call set_dpp_scope(.true.)
      res = problem_is_dcp(self)
      call set_dpp_scope(prev)
      return
   end if
end if
if (self%obj%sense > 0) then
   res = is_convex_id(self%obj%e%id)
else
   res = is_concave_id(self%obj%e%id)
end if
do i = 1, size(self%constraints)
   res = res .and. con_is_dcp(self%constraints(i))
end do
end function problem_is_dcp

!> cvxpy's Problem.is_dpp('dcp'): DCP under the DPP rules (parameter-affine products of a
!> parameter-free factor, no parameter where canonicalization needs a value); with
!> context = 'dgp', is_dgp(dpp=.true.)
recursive logical function problem_is_dpp(self, context) result(res)
class(problem), intent(in) :: self
character(len=*), intent(in), optional :: context
if (present(context)) then
   if (context == 'dgp' .or. context == 'DGP') then
      res = problem_is_dgp(self, dpp=.true.)
      return
   end if
end if
res = problem_is_dcp(self, dpp=.true.)
end function problem_is_dpp

!> the problem has boolean or integer variables
recursive logical function problem_is_mixed_integer(self) result(res)
class(problem), intent(in) :: self
type(expr), allocatable :: v(:)
integer :: i
v = problem_variables(self)
res = .false.
do i = 1, size(v)
   res = res .or. pool(v(i)%id)%boolean .or. pool(v(i)%id)%integral
end do
end function problem_is_mixed_integer

!> the parameters of the problem: those of the objective, then of the constraints
recursive function problem_parameters(self) result(pars)
class(problem), intent(in) :: self
type(expr), allocatable :: pars(:)
pars = problem_leaves(self, k_parameter)
end function problem_parameters

!> the variables of the problem: those of the objective, then of the constraints
recursive function problem_variables(self) result(vars)
class(problem), intent(in) :: self
type(expr), allocatable :: vars(:)
vars = problem_leaves(self, k_variable)
end function problem_variables

recursive function problem_leaves(self, kind) result(vars)
class(problem), intent(in) :: self
integer, intent(in) :: kind
type(expr), allocatable :: vars(:)
integer, allocatable :: list(:)
logical, allocatable :: seen(:)
integer :: n, i, j
allocate (seen(npool))
seen = .false.
n = 0
call collect_leaves(self%obj%e%id, kind, list, n, seen)
do i = 1, size(self%constraints)
   do j = 1, size(cpool(self%constraints(i)%id)%args)
      call collect_leaves(cpool(self%constraints(i)%id)%args(j), kind, list, n, seen)
   end do
end do
allocate (vars(n))
do i = 1, n
   vars(i)%id = list(i)
end do
end function problem_leaves

!> the data passed to Clarabel (cvxpy's get_problem_data(solver=CLARABEL)): P, q, A, b,
!> cones and offset; the objective is 1/2 x'Px + q'x + offset.  The data are those of the
!> current parameter values; a DPP problem is canonicalized once and cached.  For a
!> mixed-integer problem they are the data of the continuous relaxation.
!> enforce_dpp: error for a parametrized problem that is not DPP; ignore_dpp: treat a DPP
!> problem as non-DPP (no caching, parameters evaluated).
recursive subroutine problem_get_data(self, data, stat, errmsg, enforce_dpp, ignore_dpp)
class(problem), intent(inout) :: self
type(problem_data), intent(out) :: data
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
logical, intent(in), optional :: enforce_dpp, ignore_dpp
call obtain_data(self, data, stat, errmsg, enforce_dpp, ignore_dpp)
end subroutine problem_get_data

!> the key of the cache: the sense, objective and constraints
recursive function problem_key(self) result(key)
class(problem), intent(in) :: self
integer, allocatable :: key(:)
key = [self%obj%sense, self%obj%e%id, self%constraints%id]
end function problem_key

!> the Clarabel data for the current parameter values, from the cache when the problem is
!> DPP (cvxpy's Problem.get_problem_data with its _cache and param_prog)
recursive subroutine obtain_data(self, data, stat, errmsg, enforce_dpp, ignore_dpp)
class(problem), intent(inout) :: self
type(problem_data), intent(out) :: data
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
logical, intent(in), optional :: enforce_dpp, ignore_dpp
integer, allocatable :: key(:)
type(expr), allocatable :: pars(:)
logical :: dpp, enforce, ignore
integer :: st
character(len=:), allocatable :: msg
if (present(stat)) stat = 0
enforce = .false.
if (present(enforce_dpp)) enforce = enforce_dpp
ignore = .false.
if (present(ignore_dpp)) ignore = ignore_dpp
if (enforce .and. ignore) then
   call raise_error(cvf_value_error, 'Cannot set enforce_dpp = True and ignore_dpp = True.', &
      stat, errmsg)
   return
end if
key = problem_key(self)
if (allocated(self%cache) .and. .not. ignore) then
   if (size(self%cache_key) == size(key)) then
      if (all(self%cache_key == key)) then
         call apply_parameters(self%cache, st, msg)
         if (st /= 0) then
            call raise_error(st, msg, stat, errmsg)
            return
         end if
         data = self%cache
         return
      end if
   end if
end if
if (allocated(self%cache)) deallocate (self%cache)
pars = problem_parameters(self)
dpp = .true.
if (size(pars) > 0) then
   if (ignore) then
      dpp = .false.
   else if (problem_is_dcp(self)) then
      dpp = problem_is_dpp(self)
      if (.not. dpp) then
         if (enforce) then
            call raise_error(cvf_type_error, dpp_warning, stat, errmsg)
            return
         end if
         if (.not. self%dpp_warned) write (error_unit, '(a)') 'Warning: '//dpp_warning
         self%dpp_warned = .true.
      end if
   end if
end if
call build_problem_data(self%obj%e, self%obj%sense, self%constraints, data, st, msg, &
   dpp=dpp .and. size(pars) > 0, allow_integer=.true.)
if (st /= 0) then
   call raise_error(st, msg, stat, errmsg)
   return
end if
if (dpp .and. .not. ignore) then
   allocate (self%cache)
   self%cache = data
   self%cache_key = key
end if
end subroutine obtain_data

!> solve the problem with Clarabel: sets status and value, the values of the variables and
!> the dual values of the constraints.  verbose (default .false.) overrides settings%verbose.
!> Errors (not DCP, solver failure) stop the program unless stat is present.
!> Mixed-integer problems are solved by branch and bound (settings bnb).
!> enforce_dpp, ignore_dpp: as in get_problem_data.
!> gp = .true.: solve a geometric program (DGP) through its log-log transformation.
!> qcp = .true.: solve a quasiconvex program (DQCP, if it is not DCP) by bisection on the
!> objective value, with the bounds low and high (found if absent), the tolerance eps
!> (default 1e-6) and at most max_iters (100) bisection steps and
!> max_iters_interval_search (100) steps to find the interval, as cvxpy's bisect.
recursive subroutine problem_solve(self, stat, verbose, settings, errmsg, bnb, enforce_dpp, &
   ignore_dpp, gp, qcp, low, high, eps, max_iters, max_iters_interval_search)
class(problem), intent(inout) :: self
integer, intent(out), optional :: stat
logical, intent(in), optional :: verbose
type(clarabel_settings), intent(in), optional :: settings
character(len=:), allocatable, intent(out), optional :: errmsg
type(bnb_settings), intent(in), optional :: bnb
logical, intent(in), optional :: enforce_dpp, ignore_dpp
logical, intent(in), optional :: gp, qcp
real(kind=dp), intent(in), optional :: low, high, eps
integer, intent(in), optional :: max_iters, max_iters_interval_search
type(problem_data) :: data
type(clarabel_settings) :: set
type(clarabel_solution) :: sol
integer :: st
character(len=:), allocatable :: msg
integer :: i
logical :: use_gp, use_qcp
if (present(stat)) stat = 0
use_gp = .false.
if (present(gp)) use_gp = gp
use_qcp = .false.
if (present(qcp)) use_qcp = qcp
if (use_gp .and. use_qcp) then
   call raise_error(cvf_value_error, 'At most one of `gp` and `qcp` can be True.', stat, &
      errmsg)
   return
end if
if (use_gp) then
   call solve_gp(self, stat, verbose, settings, errmsg, enforce_dpp, ignore_dpp)
   return
end if
if (use_qcp) then
   if (.not. problem_is_dcp(self)) then
      call solve_qcp(self, stat, verbose, settings, errmsg, low, high, eps, max_iters, &
         max_iters_interval_search)
      return
   end if
end if
call obtain_data(self, data, st, msg, enforce_dpp, ignore_dpp)
if (st /= 0) then
   call raise_error(st, msg, stat, errmsg)
   return
end if
if (size(data%var_ids) == 0) then
   call solve_constant(self)
   return
end if
if (present(settings)) set = settings
set%verbose = .false.
if (present(verbose)) set%verbose = verbose
if (any([(pool(data%var_ids(i))%boolean .or. pool(data%var_ids(i))%integral, &
   i=1, size(data%var_ids))])) then
   call solve_mip(self, data, set, bnb, stat, errmsg)
   return
end if
call clarabel_solve(data%p, data%q, data%a, data%b, data%cones, sol, set)
self%num_iters = sol%iterations
self%solve_time = sol%solve_time
select case (sol%status)
case (status_solved)
   self%status = optimal
case (status_almost_solved)
   self%status = optimal_inaccurate
case (status_primal_infeasible)
   self%status = infeasible
case (status_almost_primal_infeasible)
   self%status = infeasible_inaccurate
case (status_dual_infeasible)
   self%status = unbounded
case (status_almost_dual_infeasible)
   self%status = unbounded_inaccurate
case (status_max_iterations, status_max_time)
   self%status = user_limit
case default
   self%status = solver_error
end select
select case (self%status)
case (optimal, optimal_inaccurate, user_limit)
   call recover_values(data, sol%x)
   call recover_duals(data, sol%z)
   self%value = value_scalar(self%obj%e)
case (infeasible, infeasible_inaccurate, unbounded, unbounded_inaccurate)
   call clear_values(data)
   call recover_duals(data, sol%z)
   if (self%status(1:3) == 'inf') then
      self%value = pos_inf()
   else
      self%value = neg_inf()
   end if
   if (self%obj%sense < 0) self%value = -self%value
case default
   call clear_values(data)
   self%value = nan()
   call raise_error(cvf_optimization_error, "Solver 'CLARABEL' failed. Try another "// &
      "solver, or solve with verbose=.true. for more information.", stat, errmsg)
end select
end subroutine problem_solve

!> a mixed-integer problem: branch and bound over the Clarabel relaxations; the statuses are
!> cvxpy's (optimal, infeasible, unbounded, user_limit when a node or time limit stops the
!> search, with the best solution found if any; _inaccurate when relaxations were inaccurate).
!> Dual values are not available (cleared), as in cvxpy for mixed-integer problems.
recursive subroutine solve_mip(self, data, set, bnb, stat, errmsg)
class(problem), intent(inout) :: self
type(problem_data), intent(in) :: data
type(clarabel_settings), intent(in) :: set
type(bnb_settings), intent(in), optional :: bnb
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
type(bnb_result) :: res
integer, allocatable :: idx(:)
real(kind=dp), allocatable :: lb(:), ub(:), vl(:), vu(:)
integer :: i, id, off, sz, n, k
n = 0
allocate (idx(0), lb(0), ub(0))
do i = 1, size(data%var_ids)
   id = data%var_ids(i)
   if (.not. (pool(id)%boolean .or. pool(id)%integral)) cycle
   if (has_dim_reducing_attr(id)) then
      call raise_error(cvf_not_implemented, 'integer variables with a symmetric attribute '// &
         'are not supported', stat, errmsg)
      return
   end if
   off = data%var_off(i)
   sz = pool(id)%rows*pool(id)%cols
   allocate (vl(sz), vu(sz))
   vl = neg_inf()
   vu = pos_inf()
   if (pool(id)%nonneg) vl = 0.0_dp
   if (pool(id)%nonpos) vu = 0.0_dp
   if (allocated(pool(id)%lb)) vl = max(vl, bound_vec(pool(id)%lb, sz))
   if (allocated(pool(id)%ub)) vu = min(vu, bound_vec(pool(id)%ub, sz))
   if (pool(id)%boolean) then
      vl = max(vl, 0.0_dp)
      vu = min(vu, 1.0_dp)
   end if
   ! integral bounds
   vl = merge(real(ceiling(vl - 1.0e-9_dp), dp), vl, vl > neg_inf())
   vu = merge(real(floor(vu + 1.0e-9_dp), dp), vu, vu < pos_inf())
   idx = [idx, (off + k, k=1, sz)]
   lb = [lb, vl]
   ub = [ub, vu]
   deallocate (vl, vu)
end do
call branch_and_bound(data%p, data%q, data%a, data%b, data%cones, idx, lb, ub, res, &
   bnb, set)
self%num_iters = res%iterations
self%solve_time = res%solve_time
self%bnb_nodes = res%nodes
do i = 1, size(data%user_cons)
   call set_dual_internal(data%user_cons(i))
end do
select case (res%status)
case (bnb_optimal)
   self%status = optimal
   if (res%inaccurate) self%status = optimal_inaccurate
case (bnb_infeasible)
   self%status = infeasible
   if (res%inaccurate) self%status = infeasible_inaccurate
case (bnb_unbounded)
   self%status = unbounded
   if (res%inaccurate) self%status = unbounded_inaccurate
case (bnb_limit)
   self%status = user_limit
case default
   self%status = solver_error
end select
if (allocated(res%x)) then
   call recover_values(data, res%x)
   self%value = value_scalar(self%obj%e)
   self%bnb_bound = self%obj%sense*(res%bound + data%offset)
else
   call clear_values(data)
   select case (self%status)
   case (infeasible, infeasible_inaccurate)
      self%value = pos_inf()
   case (unbounded, unbounded_inaccurate)
      self%value = neg_inf()
   case default
      self%value = nan()
   end select
   if (self%obj%sense < 0) self%value = -self%value
   self%bnb_bound = self%value
   if (self%status == solver_error) call raise_error(cvf_optimization_error, &
      "Solver 'CLARABEL' failed on the root relaxation of the mixed-integer problem.", &
      stat, errmsg)
end if
end subroutine solve_mip

recursive function bound_vec(b, sz) result(v)
real(kind=dp), intent(in) :: b(:, :)
integer, intent(in) :: sz
real(kind=dp), allocatable :: v(:)
if (size(b) == 1) then
   allocate (v(sz))
   v = b(1, 1)
else
   v = reshape(b, [sz])
end if
end function bound_vec

!> a problem without variables (cvxpy's ConstantSolver)
recursive subroutine solve_constant(self)
class(problem), intent(inout) :: self
integer :: i
logical :: feasible
real(kind=dp), allocatable :: a(:, :), b(:, :)
real(kind=dp), parameter :: tol = 1.0e-8_dp
feasible = .true.
do i = 1, size(self%constraints)
   associate (c => cpool(self%constraints(i)%id))
      a = evaluate(c%args(1))
      select case (c%kind)
      case (c_equality)
         b = evaluate(c%args(2))
         feasible = feasible .and. all(abs(a - b) <= tol)
      case (c_inequality)
         b = evaluate(c%args(2))
         feasible = feasible .and. all(a - b <= tol)
      case (c_zero)
         feasible = feasible .and. all(abs(a) <= tol)
      case (c_nonneg)
         feasible = feasible .and. all(a >= -tol)
      case (c_nonpos)
         feasible = feasible .and. all(a <= tol)
      end select
   end associate
end do
if (feasible) then
   self%status = optimal
   self%value = value_scalar(self%obj%e)
else
   self%status = infeasible
   self%value = pos_inf()
   if (self%obj%sense < 0) self%value = neg_inf()
end if
end subroutine solve_constant

end module cvf_problem
