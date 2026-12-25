!> Least squares with constraints: minimize ||A x - b||^2 subject to 0 <= x <= 1 and
!> sum(x) = 1 (a QP: the quadratic objective goes to Clarabel as its matrix P).
!> Run with: fpm run --example constrained_lsq
program constrained_lsq
use cvxfort
implicit none
integer, parameter :: m = 8, n = 4
real(kind=dp) :: a(m, n), b(m)
type(expr) :: x
type(constraint), allocatable :: cons(:)
type(problem) :: prob
integer :: i, j
do j = 1, n
   do i = 1, m
      a(i, j) = cos(0.5_dp*i*j + j)
   end do
end do
b = [(i/8.0_dp, i = 1, m)]
x = variable(n, name='x')
cons = [x >= 0.0_dp, x <= 1.0_dp, sum(x) == 1.0_dp]
prob = problem(minimize(sum_squares((a .mm. x) - b)), cons)
call prob%solve(verbose=.false.)
print '(a, a)', 'status: ', prob%status
print '(a, f12.6)', 'optimal value:', prob%value
print '(a, 4f12.6)', 'x:', x%value_vec()
print '(a, f12.6)', 'dual value of sum(x) == 1:', cons(3)%dual_scalar()
! cvxpy 1.9.4 (CLARABEL): value 3.372035, x = 0 0.107094 0.409527 0.483379, dual -0.673600
end program constrained_lsq
