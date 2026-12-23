!> Quasiconvex programs: problem%is_dqcp and problem%solve(qcp=.true.).  Translated from cvxpy
!> problems/problem.py (is_dqcp, the qcp branch of _solve), problems/objective.py (is_dqcp)
!> and reductions/solvers/bisection.py (bisect, _find_bisection_interval, _bisect).
!>
!> A maximization is flipped to the minimization of -f (cvxpy's FlipObjective, with low and
!> high negated and swapped).  cvf_dqcp's dqcp2dcp gives the feasibility problem and the
!> problem "objective <= t" for a parameter t; each bisection step sets t, evaluates the lazy
!> constraints and solves the feasibility problem minimize 0 (with the parameters evaluated,
!> cvxpy's non-DPP path, without its warning); a step stopped by the iteration limit counts
!> as infeasible (cvxpy counts it as feasible).  The values of the variables are those of the
!> last feasible step (0 for variables absent from it) and the optimal value is the
!> objective at that point, as cvxpy's unpack.
submodule (cvf_problem) cvf_bisection
use cvf_dqcp, only: is_quasiconvex_id, is_quasiconcave_id, con_is_dqcp, dqcp2dcp, &
   lower_lazy, tighten_lower, tighten_upper, bisection_data, con_list, dqcp_error
use cvf_atoms_affine, only: operator(-)
implicit none

contains

module procedure problem_is_dqcp
integer :: i
if (self%obj%sense > 0) then
   res = is_quasiconvex_id(self%obj%e%id)
else
   res = is_quasiconcave_id(self%obj%e%id)
end if
do i = 1, size(self%constraints)
   if (.not. res) exit
   res = con_is_dqcp(self%constraints(i))
end do
end procedure problem_is_dqcp

module procedure solve_qcp
type(bisection_data) :: bd
type(expr) :: obj
type(expr), allocatable :: vars(:)
type(dense_array), allocatable :: soln(:)
type(clarabel_settings) :: set
real(kind=dp) :: lo, hi, tol, query, query_low
logical :: has_lo, has_hi, verb, have_soln, infeasible_low, feasible_high, done
integer :: st, i, it, maxit, maxit_int
character(len=:), allocatable :: msg, lstatus, soln_status
if (present(stat)) stat = 0
if (.not. problem_is_dqcp(self)) then
   call raise_error(cvf_type_error, dqcp_error, stat, errmsg)
   return
end if
verb = .false.
if (present(verbose)) verb = verbose
if (present(settings)) set = settings
set%verbose = .false.
tol = 1.0e-6_dp
if (present(eps)) tol = eps
maxit = 100
if (present(max_iters)) maxit = max_iters
maxit_int = 100
if (present(max_iters_interval_search)) maxit_int = max_iters_interval_search
has_lo = present(low)
has_hi = present(high)
lo = 0.0_dp
hi = 0.0_dp
obj = self%obj%e
if (self%obj%sense < 0) then
   ! FlipObjective: minimize -f, the bounds change sign
   obj = -obj
   if (has_hi) lo = -high
   if (has_lo) hi = -low
   has_lo = present(high)
   has_hi = present(low)
else
   if (has_lo) lo = low
   if (has_hi) hi = high
end if
call dqcp2dcp(obj, self%constraints, bd, st, msg)
if (st /= 0) then
   call raise_error(st, msg, stat, errmsg)
   return
end if
vars = problem_variables(self)
allocate (soln(size(vars)))
have_soln = .false.
soln_status = optimal
if (verb) write (*, '(a)') 'Preparing to bisect problem'
! the feasibility problem
call lower_solve(bd%feas, lstatus)
if (st /= 0) return
if (is_infeasible(lstatus)) then
   if (verb) write (*, '(a)') 'Problem is infeasible.'
   self%status = infeasible
   self%value = pos_inf()
   if (self%obj%sense < 0) self%value = neg_inf()
   do i = 1, size(vars)
      call set_leaf_value_internal(vars(i)%id)
   end do
   return
end if
! _find_bisection_interval
if (.not. (has_lo .and. has_hi)) then
   if (verb) write (*, '(a)') 'Finding interval for bisection ...'
   if (.not. has_lo) lo = merge(0.0_dp, -1.0_dp, is_nonneg_id(bd%t%id))
   if (.not. has_hi) hi = merge(0.0_dp, 1.0_dp, is_nonpos_id(bd%t%id))
   infeasible_low = is_nonneg_id(bd%t%id)
   feasible_high = is_nonpos_id(bd%t%id)
   done = .false.
   do it = 1, maxit_int
      if (.not. feasible_high) then
         call set_t(hi)
         call lower_solve(bd%param, lstatus)
         if (st /= 0) return
         if (is_infeasible(lstatus)) then
            lo = hi
            hi = merge(hi*2.0_dp, 1.0_dp, hi /= 0.0_dp)
            cycle
         else if (solution_present(lstatus)) then
            feasible_high = .true.
         else
            call fail('Solver failed with status '//lstatus)
            return
         end if
      end if
      if (.not. infeasible_low) then
         call set_t(lo)
         call lower_solve(bd%param, lstatus)
         if (st /= 0) return
         if (is_infeasible(lstatus)) then
            infeasible_low = .true.
         else if (solution_present(lstatus)) then
            hi = lo
            lo = merge(lo*2.0_dp, -1.0_dp, lo /= 0.0_dp)
            cycle
         else
            call fail('Solver failed with status '//lstatus)
            return
         end if
      end if
      if (infeasible_low .and. feasible_high) then
         done = .true.
         exit
      end if
   end do
   if (.not. done) then
      call fail('Unable to find suitable interval for bisection; your problem may be '// &
         'unbounded..')
      return
   end if
end if
if (verb) write (*, '(a,f0.6,a,f0.6)') 'initial lower bound: ', lo, &
   ', initial upper bound: ', hi
! _bisect
have_soln = .false.
query_low = lo
done = .false.
do it = 0, maxit - 1
   if (have_soln .and. hi - lo <= tol) then
      done = .true.
      exit
   end if
   if (lo > hi) exit
   query = (query_low + hi)/2.0_dp
   if (verb .and. mod(it, 5) == 0) write (*, '(a,i0,a,3(1x,es14.6))') '(iteration ', it, &
      ') lower bound, upper bound, query point:', lo, hi, query
   call set_t(query)
   call lower_solve(bd%param, lstatus)
   if (st /= 0) return
   if (is_infeasible(lstatus)) then
      lo = tighten_lower(bd%tighten, query)
      query_low = lo
   else if (solution_present(lstatus)) then
      call save_soln()
      soln_status = lstatus
      hi = tighten_upper(bd%tighten, query)
      query_low = lo
   else
      if (query == hi) then
         call fail('Solver failed at every query point between the current bisection '// &
            'bounds; unable to make progress.')
         return
      end if
      query_low = query
   end if
end do
if (.not. done) then
   call fail('Max iters hit during bisection.')
   return
end if
if (verb) write (*, '(a,f0.6,a,f0.7)') 'Bisection completed, with lower bound ', lo, &
   ' and upper bound ', hi
do i = 1, size(vars)
   call set_leaf_value_internal(vars(i)%id, soln(i)%a)
end do
self%status = soln_status
self%value = value_scalar(self%obj%e)

contains

   !> cvxpy's _lower_problem and _solve: the feasibility problem with the lazy constraints
   !> evaluated; lstat is the status ('infeasible' when a lazy constraint is False)
   recursive subroutine lower_solve(cl, lstat)
   type(con_list), intent(in) :: cl
   character(len=:), allocatable, intent(out) :: lstat
   type(constraint), allocatable :: cons(:)
   type(constraint) :: c
   type(problem) :: lp
   integer :: j, res, lst
   character(len=:), allocatable :: lmsg
   lstat = infeasible
   if (cl%infeasible) return
   cons = cl%cons
   do j = 1, size(cl%lazy)
      call lower_lazy(cl%lazy(j), res, c)
      if (res < 0) return
      if (res > 0) cons = [cons, c]
   end do
   lp = problem(minimize(constant(0.0_dp)), cons)
   call lp%solve(lst, settings=set, errmsg=lmsg, ignore_dpp=.true.)
   if (lst == cvf_optimization_error) then
      lstat = solver_error
   else if (lst /= 0) then
      st = lst
      call raise_error(lst, lmsg, stat, errmsg)
   else
      lstat = lp%status
   end if
   end subroutine lower_solve

   recursive subroutine set_t(tv)
   real(kind=dp), intent(in) :: tv
   call set_leaf_value_internal(bd%t%id, reshape([tv], [1, 1]))
   end subroutine set_t

   !> the values of the problem's variables (0 where absent, Dqcp2Dcp.invert)
   recursive subroutine save_soln()
   integer :: j
   do j = 1, size(vars)
      soln(j)%a = evaluate(vars(j)%id)
      where (soln(j)%a /= soln(j)%a) soln(j)%a = 0.0_dp
   end do
   have_soln = .true.
   end subroutine save_soln

   recursive subroutine fail(m)
   character(len=*), intent(in) :: m
   st = cvf_optimization_error
   self%status = solver_error
   self%value = nan()
   call raise_error(cvf_optimization_error, m, stat, errmsg)
   end subroutine fail

end procedure solve_qcp

!> infeasible or infeasible_inaccurate; deviation: also user_limit, a feasibility problem
!> stopped by the iteration limit (just outside the feasible set the iterates of Clarabel
!> can diverge, where Clarabel.rs ends with an almost-infeasible status; cvxpy counts
!> user_limit as feasible)
recursive logical function is_infeasible(s)
character(len=*), intent(in) :: s
is_infeasible = s == infeasible .or. s == infeasible_inaccurate .or. s == user_limit
end function is_infeasible

!> cvxpy's SOLUTION_PRESENT, without user_limit (see is_infeasible)
recursive logical function solution_present(s)
character(len=*), intent(in) :: s
solution_present = s == optimal .or. s == optimal_inaccurate
end function solution_present

end submodule cvf_bisection
