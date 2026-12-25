!> Mixed-integer program: a 0-1 knapsack, maximize the value of the items chosen subject to a
!> weight capacity, solved by cvxfort's branch and bound over Clarabel relaxations.
!> Run with: fpm run --example mip_knapsack
program mip_knapsack
use cvxfort
implicit none
real(kind=dp), parameter :: val(7) = [10.0_dp, 13.0_dp, 7.0_dp, 8.0_dp, 9.0_dp, 4.0_dp, &
   11.0_dp]
real(kind=dp), parameter :: wt(7) = [5.0_dp, 7.0_dp, 3.0_dp, 4.0_dp, 6.0_dp, 2.0_dp, 5.0_dp]
real(kind=dp), parameter :: capacity = 17.0_dp
type(expr) :: x
type(problem) :: prob
x = variable(7, boolean=.true., name='x')
prob = problem(maximize(matmul(val, x)), [matmul(wt, x) <= capacity])
print '(a, l2)', 'mixed integer:', prob%is_mixed_integer()
call prob%solve(verbose=.false.)
print '(a, a)', 'status: ', prob%status
print '(a, f8.3)', 'total value:', prob%value
print '(a, 7i3)', 'items chosen:', nint(x%value_vec())
print '(a, f8.3)', 'total weight:', dot_product(wt, x%value_vec())
print '(a, i6)', 'relaxations solved:', prob%bnb_nodes
! cvxpy 1.9.4 (default MIP solver): value 36, items 1 0 1 1 0 0 1
end program mip_knapsack
