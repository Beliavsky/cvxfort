!> Tests of mixed-integer problems solved by branch and bound over Clarabel relaxations
!> (cvf_branch_and_bound), against HiGHS (MILPs) and enumeration (MIQP, MISOCP, boolean
!> least squares) in tools/ref_dpp_mip.py: knapsack, assignment, facility location, a general
!> integer MILP, a mixed-integer QP, boolean least squares, a mixed-integer SOCP, infeasible
!> and unbounded problems, limits and a parametrized (DPP) mixed-integer problem.
program test_mip
use cvf_kinds, only: dp, pos_inf, neg_inf
use cvf_expression
use cvf_atoms_affine
use cvf_constraint
use cvf_atoms_quad
use cvf_problem
use cvf_canon, only: num_canonicalizations
use cvf_test_utils, only: load_reference, ref, ref_matrix, check, check_true, finish_tests
implicit none
real(kind=dp), parameter :: stol = 1.0e-6_dp

call load_reference('test/reference_dpp_mip.txt')
call test_knapsack()
call test_assignment()
call test_facility()
call test_general_integer()
call test_miqp()
call test_bls()
call test_misocp()
call test_infeasible()
call test_unbounded()
call finish_tests('test_mip')

contains

function row(v) result(a)
real(kind=dp), intent(in) :: v(:)
real(kind=dp), allocatable :: a(:, :)
a = reshape(v, [1, size(v)])
end function row

subroutine test_knapsack()
real(kind=dp), allocatable :: v(:), w(:), cap(:)
type(expr) :: x, capp
type(problem) :: prob
type(bnb_settings) :: bs
integer :: n0
v = ref('knap_in_v')
w = ref('knap_in_w')
cap = ref('knap_in_cap')
x = variable(size(v), boolean=.true.)
prob = problem(maximize(row(v) .mm. x), [(row(w) .mm. x) <= cap(1)])
call check_true('knapsack is mixed-integer', prob%is_mixed_integer())
call prob%solve()
call check_true('knapsack status '//prob%status, prob%status == optimal)
call check('knapsack value', [prob%value], atol=stol, rtol=stol, expected=ref('knap_value'))
if (nint(sum(ref('knap_unique'))) == 1) call check('knapsack x', x%value_vec(), &
   atol=stol, rtol=stol, expected=ref('knap_x'))
call check_true('knapsack bound', abs(prob%bnb_bound - prob%value) < 1.0e-6_dp* &
   max(1.0_dp, abs(prob%value)))
write (*, '(a,i0,a)') '   knapsack: ', prob%bnb_nodes, ' nodes (best-first)'
! depth-first search gives the same optimum
bs%depth_first = .true.
call prob%solve(bnb=bs)
call check('knapsack depth-first value', [prob%value], atol=stol, rtol=stol, &
   expected=ref('knap_value'))
write (*, '(a,i0,a)') '   knapsack: ', prob%bnb_nodes, ' nodes (depth-first)'
! node limit: user_limit
bs = bnb_settings()
bs%max_nodes = 1
call prob%solve(bnb=bs)
call check_true('knapsack node limit: user_limit', prob%status == user_limit)
! a parametrized capacity (DPP): one canonicalization for both solves
capp = parameter(nonneg=.true.)
prob = problem(maximize(row(v) .mm. x), [(row(w) .mm. x) <= capp])
n0 = num_canonicalizations()
call capp%set_value(0.0_dp)
call prob%solve()
call check_true('knapsack capacity 0', prob%status == optimal .and. abs(prob%value) < 1.0e-6_dp)
call capp%set_value(cap(1))
call prob%solve()
call check('knapsack parametrized capacity', [prob%value], atol=stol, rtol=stol, &
   expected=ref('knap_value'))
call check_true('knapsack DPP: one canonicalization', num_canonicalizations() - n0 == 1)
end subroutine test_knapsack

subroutine test_assignment()
real(kind=dp), allocatable :: c(:, :)
type(expr) :: x
type(problem) :: prob
type(constraint), allocatable :: cons(:)
c = ref_matrix('asg_in_C', 5)
x = variable(5, 5, boolean=.true.)
cons = [sum(x, dim=1) == 1.0_dp, sum(x, dim=2) == 1.0_dp]
prob = problem(minimize(sum(constant(c)*x)), cons)
call prob%solve()
call check_true('assignment status', prob%status == optimal)
call check('assignment value', [prob%value], atol=stol, rtol=stol, expected=ref('asg_value'))
call check('assignment X', x%value_vec(), atol=stol, rtol=stol, expected=ref('asg_X'))
call check_true('assignment: no duals', all(cons(1)%dual_vec() /= cons(1)%dual_vec()))
end subroutine test_assignment

subroutine test_facility()
real(kind=dp), allocatable :: f(:), d(:, :), dem(:), cap(:)
type(expr) :: y, z
type(problem) :: prob
f = ref('fac_in_f')
d = ref_matrix('fac_in_D', 7)
dem = ref('fac_in_d')
cap = ref('fac_in_cap')
y = variable(4, boolean=.true.)
z = variable(4, 7, nonneg=.true.)
prob = problem(minimize((row(f) .mm. y) + sum(constant(d)*z)), &
   [sum(z, dim=1) == 1.0_dp, (z .mm. dem) <= constant(cap)*y, z <= 1.0_dp])
call prob%solve()
call check_true('facility status', prob%status == optimal)
call check('facility value', [prob%value], atol=stol, rtol=stol, expected=ref('fac_value'))
call check('facility open', y%value_vec(), atol=stol, rtol=stol, expected=ref('fac_y'))
end subroutine test_facility

subroutine test_general_integer()
type(expr) :: x
type(problem) :: prob
real(kind=dp), parameter :: a(2, 3) = reshape([2.0_dp, -1.0_dp, 1.0_dp, 2.0_dp, 3.0_dp, &
   1.0_dp], [2, 3])
x = variable(3, integer=.true.)
prob = problem(maximize(row([3.0_dp, -2.0_dp, 4.0_dp]) .mm. x), &
   [(a .mm. x) <= [7.5_dp, 4.2_dp], x >= -3.0_dp, x <= 4.0_dp])
call prob%solve()
call check_true('general integer status', prob%status == optimal)
call check('general integer value', [prob%value], atol=stol, rtol=stol, &
   expected=ref('gint_value'))
call check('general integer x', x%value_vec(), atol=stol, rtol=stol, expected=ref('gint_x'))
end subroutine test_general_integer

subroutine test_miqp()
real(kind=dp), allocatable :: c(:), d(:), s(:)
type(expr) :: x, y
type(problem) :: prob
c = ref('miqp_in_c')
d = ref('miqp_in_d')
s = ref('miqp_in_s')
x = variable(3, integer=.true.)
y = variable(2)
prob = problem(minimize(sum_squares(x - c) + sum_squares(y - d)), &
   [sum(y) + sum(x) == s(1), y >= -2.0_dp, x >= -3.0_dp, x <= 3.0_dp])
call prob%solve()
call check_true('MIQP status', prob%status == optimal)
call check('MIQP value', [prob%value], atol=stol, rtol=stol, expected=ref('miqp_value'))
call check('MIQP x', x%value_vec(), atol=stol, rtol=stol, expected=ref('miqp_x'))
call check('MIQP y', y%value_vec(), atol=1.0e-5_dp, rtol=1.0e-5_dp, expected=ref('miqp_y'))
end subroutine test_miqp

subroutine test_bls()
real(kind=dp), allocatable :: a(:, :), b(:)
type(expr) :: x
type(problem) :: prob
a = ref_matrix('bls_in_A', 6)
b = ref('bls_in_b')
x = variable(6, boolean=.true.)
prob = problem(minimize(sum_squares((a .mm. x) - b)))
call prob%solve()
call check_true('boolean least squares status', prob%status == optimal)
call check('boolean least squares value', [prob%value], atol=stol, rtol=stol, &
   expected=ref('bls_value'))
call check('boolean least squares x', x%value_vec(), atol=stol, rtol=stol, &
   expected=ref('bls_x'))
end subroutine test_bls

subroutine test_misocp()
real(kind=dp), allocatable :: x0(:), c(:)
type(expr) :: x, t
type(problem) :: prob
x0 = ref('misocp_in_x0')
c = ref('misocp_in_c')
x = variable(3, integer=.true.)
t = variable()
prob = problem(minimize((row(c) .mm. x) + t), [soc(t, x - x0), t <= 2.2_dp])
call prob%solve()
call check_true('MISOCP status', prob%status == optimal)
call check('MISOCP value', [prob%value], atol=stol, rtol=stol, expected=ref('misocp_value'))
call check('MISOCP x', x%value_vec(), atol=stol, rtol=stol, expected=ref('misocp_x'))
end subroutine test_misocp

subroutine test_infeasible()
type(expr) :: x, z
type(problem) :: prob
x = variable(integer=.true.)
prob = problem(minimize(x), [2.0_dp*x == 1.0_dp])
call prob%solve()
call check_true('infeasible MIP (2x == 1) status '//prob%status, prob%status == infeasible)
call check_true('infeasible MIP value', prob%value == pos_inf())
call check_true('cvxpy reference infeasible', nint(sum(ref('inf1_status'))) == 1)
z = variable(integer=.true., lb=[0.2_dp], ub=[0.8_dp])
prob = problem(maximize(z))
call prob%solve()
call check_true('infeasible MIP (bounds) status', prob%status == infeasible)
call check_true('infeasible MIP maximize value', prob%value == neg_inf())
end subroutine test_infeasible

subroutine test_unbounded()
type(expr) :: x
type(problem) :: prob
x = variable(2, integer=.true.)
prob = problem(minimize(sum(x)), [index(x, 1) >= 0.5_dp])
call prob%solve()
call check_true('unbounded MIP status '//prob%status, prob%status == unbounded)
call check_true('unbounded MIP value', prob%value == neg_inf())
end subroutine test_unbounded

end program test_mip
