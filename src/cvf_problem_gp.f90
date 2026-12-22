!> Geometric programs: problem%is_dgp and problem%solve(gp=.true.).  Translated from cvxpy
!> problems/problem.py (is_dgp, the gp branch of _solve), problems/objective.py (is_dgp) and
!> the inversion of reductions/dgp2dcp/dgp2dcp.py.
!>
!> The first gp solve reduces the problem with cvf_dgp's dgp2dcp to a DCP problem in the logs
!> of the variables (positive parameters become parameters holding their logs) and keeps it
!> in self%gp_inner; later solves only update the log parameters, so that a problem that is
!> DPP in log space is not canonicalized again (cvxpy's DGP DPP path).  The values of the
!> variables are the exponentials of the log variables, the optimal value is the objective
!> at that point (exp of the log-space value when there is no solution), and the dual values
!> are those of the log-space constraints, as in cvxpy.
submodule (cvf_problem) cvf_problem_gp
use cvf_dgp, only: is_log_log_convex_id, is_log_log_concave_id, con_is_dgp, dgp2dcp, &
   dgp_error
implicit none

contains

module procedure problem_is_dgp
logical :: d, prev
integer :: i
d = .false.
if (present(dpp)) d = dpp
prev = dpp_scope_active()
if (d) call set_dpp_scope(.true.)
if (self%obj%sense > 0) then
   res = is_log_log_convex_id(self%obj%e%id)
else
   res = is_log_log_concave_id(self%obj%e%id)
end if
call set_dpp_scope(prev)
do i = 1, size(self%constraints)
   if (.not. res) exit
   res = con_is_dgp(self%constraints(i), dpp=d)
end do
end procedure problem_is_dgp

module procedure solve_gp
type(expr) :: nobj
type(constraint), allocatable :: ncons(:)
integer, allocatable :: key(:), vmap(:, :), pmap(:, :)
real(kind=dp), allocatable :: v(:, :)
integer :: st, i
logical :: rebuild
character(len=:), allocatable :: msg
if (present(stat)) stat = 0
if (.not. problem_is_dgp(self)) then
   msg = dgp_error
   if (problem_is_dcp(self)) msg = dgp_error//' However, the problem does follow DCP '// &
      'rules. Consider calling solve() without gp=.true.'
   call raise_error(cvf_type_error, msg, stat, errmsg)
   return
end if
key = problem_key(self)
rebuild = .not. allocated(self%gp_inner)
if (.not. rebuild) then
   rebuild = size(self%gp_key) /= size(key)
   if (.not. rebuild) rebuild = any(self%gp_key /= key)
end if
if (rebuild) then
   call dgp2dcp(self%obj%e, self%constraints, nobj, ncons, vmap, pmap, st, msg)
   if (st /= 0) then
      call raise_error(st, msg, stat, errmsg)
      return
   end if
   if (allocated(self%gp_inner)) deallocate (self%gp_inner)
   allocate (self%gp_inner)
   if (self%obj%sense > 0) then
      self%gp_inner = problem(minimize(nobj), ncons)
   else
      self%gp_inner = problem(maximize(nobj), ncons)
   end if
   self%gp_vmap = vmap
   self%gp_pmap = pmap
   self%gp_key = key
end if
! cvxpy's Dgp2Dcp.update_parameters: the log parameters hold the logs of the values
do i = 1, size(self%gp_pmap, 2)
   v = evaluate(self%gp_pmap(1, i))
   if (any(v /= v)) then
      call raise_error(cvf_value_error, 'A Parameter (whose name is '''// &
         pool(self%gp_pmap(1, i))%name//''') does not have a value associated with it.', &
         stat, errmsg)
      return
   end if
   call set_leaf_value_internal(self%gp_pmap(2, i), log(v))
end do
call self%gp_inner%solve(st, verbose, settings, msg, enforce_dpp=enforce_dpp, &
   ignore_dpp=ignore_dpp)
self%status = self%gp_inner%status
self%num_iters = self%gp_inner%num_iters
self%solve_time = self%gp_inner%solve_time
select case (self%status)
case (optimal, optimal_inaccurate, user_limit)
   do i = 1, size(self%gp_vmap, 2)
      call set_leaf_value_internal(self%gp_vmap(1, i), exp(evaluate(self%gp_vmap(2, i))))
   end do
   self%value = value_scalar(self%obj%e)
case default
   do i = 1, size(self%gp_vmap, 2)
      call set_leaf_value_internal(self%gp_vmap(1, i))
   end do
   self%value = exp(self%gp_inner%value)
end select
do i = 1, size(self%constraints)
   if (allocated(cpool(self%gp_inner%constraints(i)%id)%dual)) then
      call set_dual_internal(self%constraints(i)%id, cpool(self%gp_inner%constraints(i)%id)%dual)
   else
      call set_dual_internal(self%constraints(i)%id)
   end if
end do
if (st /= 0) call raise_error(st, msg, stat, errmsg)
end procedure solve_gp

end submodule cvf_problem_gp
