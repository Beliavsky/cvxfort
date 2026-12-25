!> Geometric program: the box of largest volume h w d with wall area 2(h w + h d) <= 100,
!> floor area w d <= 10 and bounded aspect ratios, solved with solve(gp=.true.) (cvxpy's
!> DGP: the problem is log-log convex and is solved in the logarithms of the variables).
!> Run with: fpm run --example gp_box
program gp_box
use cvxfort
implicit none
type(expr) :: h, w, d
type(problem) :: prob
h = variable(pos=.true., name='h')
w = variable(pos=.true., name='w')
d = variable(pos=.true., name='d')
prob = problem(maximize(h*w*d), [2.0_dp*(h*w + h*d) <= 100.0_dp, w*d <= 10.0_dp, &
   h/w >= 0.5_dp, h/w <= 2.0_dp, d/w >= 0.5_dp, d/w <= 2.0_dp])
print '(a, 2l2)', 'is_dgp, is_dcp:', prob%is_dgp(), prob%is_dcp()
call prob%solve(gp=.true., verbose=.false.)
print '(a, a)', 'status: ', prob%status
print '(a, f12.6)', 'volume:', prob%value
print '(a, 3f12.6)', 'h, w, d:', h%value_scalar(), w%value_scalar(), d%value_scalar()
! cvxpy 1.9.4 (CLARABEL): volume 77.459666, h, w, d = 7.745967 3.872983 2.581989
end program gp_box
