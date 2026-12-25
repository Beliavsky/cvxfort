!> Exponential-cone problems: (1) the maximum-entropy distribution on {1, ..., 5} with mean
!> 2, maximize sum(entr(p)) subject to sum(p) = 1 and sum(i p_i) = 2; (2) l2-regularized
!> logistic regression on 20 labelled points in the plane.
!> Run with: fpm run --example entropy_logistic
program entropy_logistic
use cvxfort
implicit none
integer, parameter :: m = 20
real(kind=dp) :: xf(m, 2), y(m), t
type(expr) :: p, w, b0
type(problem) :: prob
integer :: i
! (1) maximum entropy
p = variable(5, name='p')
prob = problem(maximize(sum(entr(p))), [sum(p) == 1.0_dp, &
   matmul([1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp], p) == 2.0_dp])
call prob%solve(verbose=.false.)
print '(a, a)', 'maximum entropy, status: ', prob%status
print '(a, f12.6)', 'entropy:', prob%value
print '(a, 5f10.6)', 'p:', p%value_vec()
! (2) logistic regression
do i = 1, m
   t = real(i, dp)
   xf(i, :) = [sin(t), cos(1.7_dp*t)]
   y(i) = sign(1.0_dp, xf(i, 1) + 0.5_dp*xf(i, 2) - 0.1_dp + 0.3_dp*sin(5.0_dp*t))
end do
w = variable(2, name='w')
b0 = variable(name='b')
prob = problem(minimize(sum(logistic(-(y*((xf .mm. w) + b0)))) + 0.1_dp*sum_squares(w)))
call prob%solve(verbose=.false.)
print '(a, a)', 'logistic regression, status: ', prob%status
print '(a, f12.6)', 'loss:', prob%value
print '(a, 3f12.6)', 'w, b:', w%value_vec(), b0%value_scalar()
print '(a, i0, a, i0)', 'training points classified correctly: ', &
   count(y*(matmul(xf, w%value_vec()) + b0%value_scalar()) > 0.0_dp), ' of ', m
! cvxpy 1.9.4 (CLARABEL): entropy 1.344023, p = 0.459358 0.260793 0.148064 0.084060 0.047725;
! logistic loss 3.866744, w = 4.090233 0.483396, b = 0.324109
end program entropy_logistic
