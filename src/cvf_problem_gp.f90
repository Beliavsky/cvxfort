!> Geometric programs: problem%is_dgp and problem%solve(gp=.true.).  Translated from cvxpy
!> problems/problem.py (is_dgp, the gp branch of _solve), problems/objective.py (is_dgp) and
!> the inversion of reductions/dgp2dcp/dgp2dcp.py.
!>
!> The first gp solve reduces the problem with cvf_dgp's dgp2dcp to a DCP problem in the logs
!> of the variables (positive parameters become parameters holding their logs) and keeps it
!> in a module store (slot self%gp_slot); later solves only update the log parameters, so
!> that a problem that is DPP in log space is not canonicalized again (cvxpy's DGP DPP
!> path).  The values of the variables are the exponentials of the log variables, the
!> optimal value is the objective at that point (exp of the log-space value when there is no
!> solution), and the dual values are those of the log-space constraints, as in cvxpy.
submodule (cvf_problem) cvf_problem_gp
use cvf_dgp, only: is_log_log_convex_id, is_log_log_concave_id, con_is_dgp, dgp2dcp, &
   dgp_error
implicit none

!> a cached log-log problem: the DCP problem, the maps of the variables and parameters to
!> their logs and the key of the original problem
type :: gp_entry
   type(problem) :: inner
   integer, allocatable :: vmap(:, :), pmap(:, :), key(:)
end type gp_entry

type(gp_entry), allocatable, save :: gp_store(:)
integer, save :: ngp = 0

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
integer :: st, i, s, k
real(kind=dp), allocatable :: d(:)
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
s = self%gp_slot
rebuild = s == 0
if (.not. rebuild) then
   rebuild = size(gp_store(s)%key) /= size(key)
   if (.not. rebuild) rebuild = any(gp_store(s)%key /= key)
end if
if (rebuild) then
   call dgp2dcp(self%obj%e, self%constraints, nobj, ncons, vmap, pmap, st, msg)
   if (st /= 0) then
      call raise_error(st, msg, stat, errmsg)
      return
   end if
   if (s == 0) then
      call grow_store()
      s = ngp
      self%gp_slot = s
   end if
   if (self%obj%sense > 0) then
      gp_store(s)%inner = problem(minimize(nobj), ncons)
   else
      gp_store(s)%inner = problem(maximize(nobj), ncons)
   end if
   gp_store(s)%vmap = vmap
   gp_store(s)%pmap = pmap
   gp_store(s)%key = key
end if
! cvxpy's Dgp2Dcp.update_parameters: the log parameters hold the logs of the values
do i = 1, size(gp_store(s)%pmap, 2)
   v = evaluate(gp_store(s)%pmap(1, i))
   if (any(v /= v)) then
      call raise_error(cvf_value_error, 'A Parameter (whose name is '''// &
         pool(gp_store(s)%pmap(1, i))%name//''') does not have a value associated with it.', &
         stat, errmsg)
      return
   end if
   call set_leaf_value_internal(gp_store(s)%pmap(2, i), log(v))
end do
call gp_store(s)%inner%solve(st, verbose, settings, msg, enforce_dpp=enforce_dpp, &
   ignore_dpp=ignore_dpp)
self%status = gp_store(s)%inner%status
self%num_iters = gp_store(s)%inner%num_iters
self%solve_time = gp_store(s)%inner%solve_time
select case (self%status)
case (optimal, optimal_inaccurate, user_limit)
   do i = 1, size(gp_store(s)%vmap, 2)
      call set_leaf_value_internal(gp_store(s)%vmap(1, i), exp(evaluate(gp_store(s)%vmap(2, i))))
   end do
   self%value = value_scalar(self%obj%e)
case default
   do i = 1, size(gp_store(s)%vmap, 2)
      call set_leaf_value_internal(gp_store(s)%vmap(1, i))
   end do
   self%value = exp(gp_store(s)%inner%value)
end select
do i = 1, size(self%constraints)
   k = gp_store(s)%inner%constraints(i)%id
   if (allocated(cpool(k)%dual)) then
      d = cpool(k)%dual
      call set_dual_internal(self%constraints(i)%id, d)
   else
      call set_dual_internal(self%constraints(i)%id)
   end if
end do
if (st /= 0) call raise_error(st, msg, stat, errmsg)
end procedure solve_gp

!> a new slot in the store of log-log problems
recursive subroutine grow_store()
type(gp_entry), allocatable :: tmp(:)
integer :: i
if (.not. allocated(gp_store)) allocate (gp_store(8))
if (ngp == size(gp_store)) then
   allocate (tmp(2*ngp))
   do i = 1, ngp
      tmp(i) = gp_store(i)
   end do
   call move_alloc(tmp, gp_store)
end if
ngp = ngp + 1
end subroutine grow_store

end submodule cvf_problem_gp
