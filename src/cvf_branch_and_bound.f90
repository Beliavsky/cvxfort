!> Branch and bound for mixed-integer conic problems over Clarabel relaxations.  cvxpy itself
!> delegates boolean and integer variables to mixed-integer solvers (GLPK_MI, HiGHS, SCIP,
!> GUROBI, ECOS_BB, ...); this module plays that role for cvxfort, so that mixed-integer LPs,
!> QPs and SOCPs (any problem whose relaxation Clarabel solves) can be solved.
!>
!> The problem is: minimize 1/2 x'Px + q'x subject to A x + s = b, s in the cones, and
!> x(j) integer for j in int_idx with lb <= x(j) <= ub.  Each node of the tree solves the
!> continuous relaxation with the node's bounds on the integer entries (finite bounds become
!> rows of the nonnegative cone); a node is pruned when its relaxation is infeasible or its
!> bound is no better than the incumbent within the gap tolerances, accepted as incumbent
!> when the integer entries are integral within int_tol, and otherwise split on the most
!> fractional entry (x(j) <= floor, x(j) >= ceil).  Nodes are explored best-first (lowest
!> relaxation bound, the default) or depth-first.
module cvf_branch_and_bound
use, intrinsic :: iso_fortran_env, only: int64, output_unit
use cvf_kinds, only: dp, pos_inf, neg_inf
use cvf_sparse, only: csc_matrix, csc_from_triplets, csc_nnz
use cvf_clarabel, only: clarabel_solve, clarabel_settings, clarabel_solution, cone_spec, &
   nonneg_cone, status_solved, status_primal_infeasible, status_dual_infeasible, &
   status_almost_solved, status_almost_primal_infeasible, status_almost_dual_infeasible
implicit none
private

public :: bnb_settings, bnb_result, branch_and_bound

! result statuses
integer, parameter, public :: bnb_optimal = 1     !< tree exhausted (within the gap) with a solution
integer, parameter, public :: bnb_infeasible = 2  !< tree exhausted without integer solution
integer, parameter, public :: bnb_unbounded = 3   !< unbounded relaxation
integer, parameter, public :: bnb_limit = 4       !< node or time limit reached
integer, parameter, public :: bnb_error = 5       !< the root relaxation failed

!> settings of the branch and bound
type :: bnb_settings
   integer :: max_nodes = 100000                 !< limit on the number of relaxations solved
   real(kind=dp) :: time_limit = huge(1.0_dp)    !< seconds
   real(kind=dp) :: int_tol = 1.0e-6_dp          !< integrality tolerance
   real(kind=dp) :: abs_gap = 1.0e-6_dp          !< absolute optimality gap
   real(kind=dp) :: rel_gap = 1.0e-6_dp          !< relative optimality gap
   logical :: depth_first = .false.              !< depth-first instead of best-first search
   logical :: verbose = .false.                  !< print a line per improved incumbent
end type bnb_settings

!> result of the branch and bound
type :: bnb_result
   integer :: status = 0
   logical :: inaccurate = .false.        !< some relaxation was solved inaccurately or failed
   real(kind=dp), allocatable :: x(:)     !< best integer solution (integer entries rounded)
   real(kind=dp) :: obj = huge(1.0_dp)    !< its objective 1/2 x'Px + q'x
   real(kind=dp) :: bound = -huge(1.0_dp) !< lower bound on the optimal objective
   integer :: nodes = 0                   !< relaxations solved
   integer :: iterations = 0              !< total interior-point iterations
   real(kind=dp) :: solve_time = 0.0_dp   !< seconds
end type bnb_result

!> an open node: bounds of the integer entries and the bound of its parent
type :: bnb_node
   real(kind=dp), allocatable :: lb(:), ub(:)
   real(kind=dp) :: bound = -huge(1.0_dp)
   integer :: depth = 0
end type bnb_node

contains

!> solve min 1/2 x'Px + q'x s.t. A x + s = b, s in cones, x(int_idx) integer in [lb, ub]
recursive subroutine branch_and_bound(p, q, a, b, cones, int_idx, lb, ub, result, settings, csettings)
type(csc_matrix), intent(in) :: p, a
real(kind=dp), intent(in) :: q(:), b(:)
type(cone_spec), intent(in) :: cones(:)
integer, intent(in) :: int_idx(:)
real(kind=dp), intent(in) :: lb(:), ub(:)
type(bnb_result), intent(out) :: result
type(bnb_settings), intent(in), optional :: settings
type(clarabel_settings), intent(in), optional :: csettings
type(bnb_settings) :: set
type(clarabel_settings) :: cset
type(bnb_node), allocatable :: open(:)
type(bnb_node) :: nd, child
type(clarabel_solution) :: sol
integer :: nopen, k, j, jbest, st, nint
integer(int64) :: t0, t1, rate
real(kind=dp) :: f, frac, best_frac, v, gap_tol
logical :: integral, limit
if (present(settings)) set = settings
if (present(csettings)) cset = csettings
cset%verbose = .false.
call system_clock(t0, rate)
nint = size(int_idx)
allocate (open(16))
nopen = 1
open(1)%lb = lb
open(1)%ub = ub
open(1)%bound = neg_inf()
limit = .false.
result%status = 0
do while (nopen > 0)
   call system_clock(t1)
   if (result%nodes >= set%max_nodes .or. real(t1 - t0, dp)/real(rate, dp) > set%time_limit) &
      then
      limit = .true.
      exit
   end if
   ! select a node: best-first (lowest bound, latest among ties) or depth-first (last)
   k = nopen
   if (.not. set%depth_first) then
      do j = nopen - 1, 1, -1
         if (open(j)%bound < open(k)%bound) k = j
      end do
   end if
   nd = open(k)
   open(k) = open(nopen)
   nopen = nopen - 1
   if (allocated(result%x)) then
      if (nd%bound >= result%obj - gap(result%obj, set)) cycle
   end if
   ! relaxation
   call solve_relaxation(p, q, a, b, cones, int_idx, nd%lb, nd%ub, sol, cset)
   result%nodes = result%nodes + 1
   result%iterations = result%iterations + sol%iterations
   st = sol%status
   select case (st)
   case (status_solved, status_almost_solved)
      if (st == status_almost_solved) result%inaccurate = .true.
   case (status_primal_infeasible, status_almost_primal_infeasible)
      if (st == status_almost_primal_infeasible) result%inaccurate = .true.
      cycle
   case (status_dual_infeasible, status_almost_dual_infeasible)
      result%status = bnb_unbounded
      if (st == status_almost_dual_infeasible) result%inaccurate = .true.
      exit
   case default
      result%inaccurate = .true.
      if (result%nodes == 1) then
         result%status = bnb_error
         exit
      end if
      cycle
   end select
   f = objective(p, q, sol%x)
   if (allocated(result%x)) then
      if (f >= result%obj - gap(result%obj, set)) cycle
   end if
   ! most fractional integer entry
   integral = .true.
   jbest = 0
   best_frac = -1.0_dp
   do j = 1, nint
      v = sol%x(int_idx(j))
      frac = abs(v - anint(v))
      if (frac > set%int_tol) then
         integral = .false.
         if (frac > best_frac) then
            best_frac = frac
            jbest = j
         end if
      end if
   end do
   if (integral) then
      result%x = sol%x
      do j = 1, nint
         result%x(int_idx(j)) = anint(sol%x(int_idx(j)))
      end do
      result%obj = f
      if (set%verbose) write (output_unit, '(a,i0,a,es16.8)') 'bnb: node ', result%nodes, &
         ' incumbent ', f
      cycle
   end if
   ! branch: x(j) <= floor(v) and x(j) >= ceil(v); the child on the rounding side of v is
   ! pushed last (explored first by depth-first search)
   v = sol%x(int_idx(jbest))
   if (v - floor(v) < 0.5_dp) then
      call push_child(.false.)
      call push_child(.true.)
   else
      call push_child(.true.)
      call push_child(.false.)
   end if
end do
call system_clock(t1)
result%solve_time = real(t1 - t0, dp)/real(rate, dp)
if (result%status == bnb_unbounded .or. result%status == bnb_error) return
if (limit) then
   result%status = bnb_limit
   result%bound = result%obj
   do j = 1, nopen
      result%bound = min(result%bound, open(j)%bound)
   end do
else if (allocated(result%x)) then
   result%status = bnb_optimal
   result%bound = result%obj
else
   result%status = bnb_infeasible
   result%bound = pos_inf()
end if
contains
   recursive subroutine push_child(up)
   logical, intent(in) :: up
   type(bnb_node), allocatable :: tmp(:)
   child = nd
   child%bound = f
   child%depth = nd%depth + 1
   if (up) then
      child%lb(jbest) = real(ceiling(v), dp)
   else
      child%ub(jbest) = real(floor(v), dp)
   end if
   if (child%lb(jbest) > child%ub(jbest)) return
   if (nopen == size(open)) then
      allocate (tmp(2*nopen))
      tmp(1:nopen) = open(1:nopen)
      call move_alloc(tmp, open)
   end if
   nopen = nopen + 1
   open(nopen) = child
   end subroutine push_child
end subroutine branch_and_bound

recursive real(kind=dp) function gap(obj, set)
real(kind=dp), intent(in) :: obj
type(bnb_settings), intent(in) :: set
gap = max(set%abs_gap, set%rel_gap*abs(obj))
end function gap

!> 1/2 x'Px + q'x (P full symmetric)
recursive real(kind=dp) function objective(p, q, x) result(f)
type(csc_matrix), intent(in) :: p
real(kind=dp), intent(in) :: q(:), x(:)
integer :: j, k
f = dot_product(q, x)
do j = 1, p%n
   do k = p%colptr(j), p%colptr(j + 1) - 1
      f = f + 0.5_dp*x(p%rowval(k))*p%nzval(k)*x(j)
   end do
end do
end function objective

!> the relaxation with bounds lb <= x(int_idx) <= ub: the finite bounds are rows of the
!> nonnegative cone, inserted after the existing nonnegative rows
recursive subroutine solve_relaxation(p, q, a, b, cones, int_idx, lb, ub, sol, cset)
type(csc_matrix), intent(in) :: p, a
real(kind=dp), intent(in) :: q(:), b(:)
type(cone_spec), intent(in) :: cones(:)
integer, intent(in) :: int_idx(:)
real(kind=dp), intent(in) :: lb(:), ub(:)
type(clarabel_solution), intent(out) :: sol
type(clarabel_settings), intent(in) :: cset
type(cone_spec), allocatable :: nc(:)
type(csc_matrix) :: an
real(kind=dp), allocatable :: bn(:), v(:)
integer, allocatable :: r(:), c(:)
integer :: nb, j, k, ins, ic, nz, m, inn
nb = count(lb > neg_inf()) + count(ub < pos_inf())
if (nb == 0) then
   call clarabel_solve(p, q, a, b, cones, sol, cset)
   return
end if
! insertion row: after the zero and nonnegative cones at the start of the cone list
ins = 0
inn = 0
ic = 0
do k = 1, size(cones)
   if (cones(k)%kind == 1) then
      ins = ins + cones(k)%dim
      ic = k
   else if (cones(k)%kind == 2) then
      ins = ins + cones(k)%dim
      inn = k
      exit
   else
      exit
   end if
end do
m = a%m
nz = csc_nnz(a)
allocate (r(nz + nb), c(nz + nb), v(nz + nb), bn(m + nb))
do j = 1, a%n
   do k = a%colptr(j), a%colptr(j + 1) - 1
      r(k) = a%rowval(k)
      if (r(k) > ins) r(k) = r(k) + nb
      c(k) = j
      v(k) = a%nzval(k)
   end do
end do
bn(1:ins) = b(1:ins)
bn(ins + nb + 1:m + nb) = b(ins + 1:m)
k = nz
do j = 1, size(int_idx)
   if (lb(j) > neg_inf()) then
      ! -x + s = -lb
      k = k + 1
      r(k) = ins + k - nz
      c(k) = int_idx(j)
      v(k) = -1.0_dp
      bn(r(k)) = -lb(j)
   end if
   if (ub(j) < pos_inf()) then
      ! x + s = ub
      k = k + 1
      r(k) = ins + k - nz
      c(k) = int_idx(j)
      v(k) = 1.0_dp
      bn(r(k)) = ub(j)
   end if
end do
an = csc_from_triplets(m + nb, a%n, r, c, v)
if (inn > 0) then
   nc = cones
   nc(inn)%dim = nc(inn)%dim + nb
else
   nc = [cones(1:ic), nonneg_cone(nb), cones(ic + 1:)]
end if
call clarabel_solve(p, q, an, bn, nc, sol, cset)
end subroutine solve_relaxation

end module cvf_branch_and_bound
