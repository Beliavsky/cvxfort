!> Lasso regularization path: minimize ||A x - b||^2 + lambda ||x||_1 for 20 values of the
!> parameter lambda.  The problem is DPP, so it is canonicalized once; the later solves only
!> re-apply the parameter value to the cached problem data.
!> Run with: fpm run --example lasso_path
program lasso_path
use cvxfort
implicit none
integer, parameter :: m = 30, n = 10, nlam = 20
real(kind=dp), parameter :: xtrue(n) = [1.0_dp, 0.0_dp, -0.5_dp, 0.0_dp, 0.0_dp, 2.0_dp, &
   0.0_dp, 0.0_dp, 0.3_dp, 0.0_dp]
real(kind=dp) :: a(m, n), b(m), lam, t_first, t_rest, xv(n)
type(expr) :: x, lambda
type(problem) :: prob
integer :: i, j, k
integer(kind=8) :: c0, c1, rate
do j = 1, n
   do i = 1, m
      a(i, j) = sin(0.9_dp*i*j + 0.3_dp*j*j)
   end do
end do
b = matmul(a, xtrue) + 0.1_dp*cos(2.1_dp*[(i, i = 1, m)])
x = variable(n, name='x')
lambda = parameter(nonneg=.true.)
prob = problem(minimize(sum_squares((a .mm. x) - b) + lambda*norm(x, 1.0_dp)))
print '(a, l2)', 'DPP:', prob%is_dpp()
print '(a)', '    lambda   objective     ||x||_1  nonzeros'
t_first = 0.0_dp
t_rest = 0.0_dp
do k = 1, nlam
   lam = 10.0_dp**(-2.0_dp + 3.0_dp*(k - 1)/(nlam - 1))
   call lambda%set_value(lam)
   call system_clock(c0, rate)
   call prob%solve(verbose=.false.)
   call system_clock(c1)
   if (k == 1) then
      t_first = real(c1 - c0, dp)/rate
   else
      t_rest = t_rest + real(c1 - c0, dp)/rate
   end if
   xv = x%value_vec()
   print '(es10.3, 2f12.6, i8)', lam, prob%value, sum(abs(xv)), count(abs(xv) > 1.0e-5_dp)
end do
print '(a, f9.3, a)', 'first solve (canonicalization and solve):', 1000*t_first, ' ms'
print '(a, f9.3, a)', 'later solves (average):                  ', &
   1000*t_rest/(nlam - 1), ' ms'
! cvxpy 1.9.4 (CLARABEL) objectives: lambda = 0.01: 0.177317, lambda = 0.263665: 1.135799,
! lambda = 10: 29.489180
end program lasso_path
