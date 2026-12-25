!> Quasiconvex program (cvxpy's DQCP tutorial): minimize -sqrt(x)/y subject to exp(x) <= y,
!> solved with solve(qcp=.true.) by bisection on the sublevel sets of the objective.
!> Run with: fpm run --example qcp
program qcp
use cvxfort
implicit none
type(expr) :: x, y
type(problem) :: prob
x = variable(name='x')
y = variable(pos=.true., name='y')
prob = problem(minimize(-sqrt(x)/y), [exp(x) <= y])
print '(a, 2l2)', 'is_dqcp, is_dcp:', prob%is_dqcp(), prob%is_dcp()
call prob%solve(qcp=.true., verbose=.false.)
print '(a, a)', 'status: ', prob%status
print '(a, f12.6)', 'optimal value:', prob%value
print '(a, 2f12.6)', 'x, y:', x%value_scalar(), y%value_scalar()
! cvxpy 1.9.4 (CLARABEL): value -0.428882, x = 0.500133, y = 1.648942
! (exact: x = 1/2, y = exp(1/2), value -sqrt(1/2) exp(-1/2) = -0.428882)
end program qcp
