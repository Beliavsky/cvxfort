!> Problems: objectives (minimize, maximize), the problem type with solve, is_dcp and
!> get_problem_data, and the statuses of solutions.  Translated from cvxpy
!> problems/{problem,objective}.py, reductions/solution.py, reductions/solvers/constant_solver.py
!> and the result handling of solvers/conic_solvers/clarabel_conif.py.
!>
!>    type(expr) :: x
!>    type(problem) :: prob
!>    x = variable(3, nonneg=.true.)
!>    prob = problem(minimize(sum(x)), [sum(x) >= 1.0_dp])
!>    call prob%solve()
!>    print *, prob%status, prob%value, x%value_vec()
module cvf_problem
use cvf_kinds, only: dp, nan, pos_inf, neg_inf, raise_error, cvf_value_error, &
   cvf_optimization_error
use cvf_expression
use cvf_constraint
use cvf_canon, only: problem_data, build_problem_data, recover_values, recover_duals, &
   clear_values
use cvf_clarabel, only: clarabel_solve, clarabel_settings, clarabel_solution, &
   status_solved, status_primal_infeasible, status_dual_infeasible, status_almost_solved, &
   status_almost_primal_infeasible, status_almost_dual_infeasible, status_max_iterations, &
   status_max_time
implicit none
private

public :: objective, problem, minimize, maximize, problem_data, clarabel_settings

! cvxpy's status strings
character(len=*), parameter, public :: optimal = 'optimal'
character(len=*), parameter, public :: optimal_inaccurate = 'optimal_inaccurate'
character(len=*), parameter, public :: infeasible = 'infeasible'
character(len=*), parameter, public :: infeasible_inaccurate = 'infeasible_inaccurate'
character(len=*), parameter, public :: unbounded = 'unbounded'
character(len=*), parameter, public :: unbounded_inaccurate = 'unbounded_inaccurate'
character(len=*), parameter, public :: user_limit = 'user_limit'
character(len=*), parameter, public :: solver_error = 'solver_error'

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
contains
   procedure :: solve => problem_solve
   procedure :: is_dcp => problem_is_dcp
   procedure :: get_problem_data => problem_get_data
   procedure :: variables => problem_variables
end type problem

interface problem
   module procedure new_problem
end interface problem

contains

type(objective) function minimize(e) result(o)
type(expr), intent(in) :: e
if (nsize(e) /= 1) call raise_error(cvf_value_error, 'The objective must resolve to a scalar.')
o%sense = 1
o%e = e
end function minimize

type(objective) function maximize(e) result(o)
type(expr), intent(in) :: e
if (nsize(e) /= 1) call raise_error(cvf_value_error, 'The objective must resolve to a scalar.')
o%sense = -1
o%e = e
end function maximize

real(kind=dp) function objective_value(self) result(v)
class(objective), intent(in) :: self
v = value_scalar(self%e)
end function objective_value

!> problem(objective, constraints)
type(problem) function new_problem(obj, constraints) result(p)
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

!> cvxpy's Problem.is_dcp
logical function problem_is_dcp(self) result(res)
class(problem), intent(in) :: self
integer :: i
if (self%obj%sense > 0) then
   res = is_convex_id(self%obj%e%id)
else
   res = is_concave_id(self%obj%e%id)
end if
do i = 1, size(self%constraints)
   res = res .and. con_is_dcp(self%constraints(i))
end do
end function problem_is_dcp

!> the variables of the problem: those of the objective, then of the constraints
function problem_variables(self) result(vars)
class(problem), intent(in) :: self
type(expr), allocatable :: vars(:)
integer, allocatable :: list(:)
logical, allocatable :: seen(:)
integer :: n, i, j
allocate (seen(npool))
seen = .false.
n = 0
call collect_leaves(self%obj%e%id, k_variable, list, n, seen)
do i = 1, size(self%constraints)
   do j = 1, size(cpool(self%constraints(i)%id)%args)
      call collect_leaves(cpool(self%constraints(i)%id)%args(j), k_variable, list, n, seen)
   end do
end do
allocate (vars(n))
do i = 1, n
   vars(i)%id = list(i)
end do
end function problem_variables

!> the data passed to Clarabel (cvxpy's get_problem_data(solver=CLARABEL)): P, q, A, b,
!> cones and offset; the objective is 1/2 x'Px + q'x + offset
subroutine problem_get_data(self, data, stat, errmsg)
class(problem), intent(in) :: self
type(problem_data), intent(out) :: data
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
call build_problem_data(self%obj%e, self%obj%sense, self%constraints, data, stat, errmsg)
end subroutine problem_get_data

!> solve the problem with Clarabel: sets status and value, the values of the variables and
!> the dual values of the constraints.  verbose (default .false.) overrides settings%verbose.
!> Errors (not DCP, solver failure) stop the program unless stat is present.
subroutine problem_solve(self, stat, verbose, settings, errmsg)
class(problem), intent(inout) :: self
integer, intent(out), optional :: stat
logical, intent(in), optional :: verbose
type(clarabel_settings), intent(in), optional :: settings
character(len=:), allocatable, intent(out), optional :: errmsg
type(problem_data) :: data
type(clarabel_settings) :: set
type(clarabel_solution) :: sol
integer :: st
character(len=:), allocatable :: msg
if (present(stat)) stat = 0
call build_problem_data(self%obj%e, self%obj%sense, self%constraints, data, st, msg)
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

!> a problem without variables (cvxpy's ConstantSolver)
subroutine solve_constant(self)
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
