!> Markowitz portfolio optimization: maximize mu'w - gamma w'Sigma w over long-only weights
!> that sum to 1, for several risk aversions gamma.  gamma is a nonnegative parameter, so the
!> problem is canonicalized once (DPP) and each new gamma only re-solves.
!> Run with: fpm run --example portfolio
program portfolio
use cvxfort
implicit none
integer, parameter :: n = 5
real(kind=dp), parameter :: mu(n) = [0.10_dp, 0.07_dp, 0.12_dp, 0.05_dp, 0.09_dp]
real(kind=dp), parameter :: vol(n) = [0.20_dp, 0.15_dp, 0.25_dp, 0.08_dp, 0.18_dp]
real(kind=dp), parameter :: gammas(5) = [0.5_dp, 1.0_dp, 2.0_dp, 5.0_dp, 10.0_dp]
real(kind=dp) :: sigma(n, n), wv(n)
type(expr) :: w, gamma
type(problem) :: prob
integer :: i, j, k
! covariance: the volatilities with correlations 0.4^|i-j|
do j = 1, n
   do i = 1, n
      sigma(i, j) = vol(i)*vol(j)*0.4_dp**abs(i - j)
   end do
end do
w = variable(n, name='w')
gamma = parameter(nonneg=.true.)
prob = problem(maximize(matmul(mu, w) - gamma*quad_form(w, sigma)), &
   [sum(w) == 1.0_dp, w >= 0.0_dp])
print '(a, l2)', 'DPP:', prob%is_dpp()
print '(a)', '   gamma  objective     return  volatility  weights'
do k = 1, size(gammas)
   call gamma%set_value(gammas(k))
   call prob%solve(verbose=.false.)
   wv = w%value_vec()
   print '(f8.2, 3f11.5, 2x, 5f8.4)', gammas(k), prob%value, dot_product(mu, wv), &
      sqrt(dot_product(wv, matmul(sigma, wv))), wv
end do
! cvxpy 1.9.4 (CLARABEL) objectives: 0.095973 0.084869 0.066906 0.036721 0.006096;
! weights for gamma = 1: 0.353373 0 0.357685 0 0.288941
end program portfolio
