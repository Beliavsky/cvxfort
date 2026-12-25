!> Semidefinite program: the Goemans-Williamson relaxation of max-cut on a graph with 6 nodes,
!> maximize trace(L X)/4 subject to diag(X) = 1, X positive semidefinite, with L the graph
!> Laplacian.  A cut is rounded from the signs of the leading eigenvector of X and compared
!> with the best cut found by enumeration.
!> Run with: fpm run --example sdp_maxcut
program sdp_maxcut
use cvxfort
use cvf_linalg, only: eigh
implicit none
integer, parameter :: nn = 6, ne = 9
integer, parameter :: edges(2, ne) = reshape([1, 2, 1, 3, 2, 3, 2, 4, 3, 5, 4, 5, 4, 6, 5, 6, &
   1, 6], [2, ne])
real(kind=dp) :: wm(nn, nn), lap(nn, nn), xv(nn, nn), ev(nn), vecs(nn, nn), s(nn)
type(expr) :: x
type(problem) :: prob
integer :: i, best, mask
wm = 0.0_dp
do i = 1, ne
   wm(edges(1, i), edges(2, i)) = 1.0_dp
   wm(edges(2, i), edges(1, i)) = 1.0_dp
end do
lap = -wm
do i = 1, nn
   lap(i, i) = sum(wm(i, :))
end do
x = variable(nn, nn, psd=.true., name='X')
prob = problem(maximize(trace(lap .mm. x)/4.0_dp), [diag(x) == 1.0_dp])
call prob%solve(verbose=.false.)
print '(a, a)', 'status: ', prob%status
print '(a, f12.6)', 'SDP upper bound on the maximum cut:', prob%value
xv = x%value()
call eigh(xv, ev, vecs)
s = merge(1.0_dp, -1.0_dp, vecs(:, maxloc(ev, 1)) >= 0.0_dp)
print '(a, f6.1, a, 6i3)', 'rounded cut:', cut(s), '   sides:', nint(s)
best = 0
do mask = 0, 2**(nn - 1) - 1
   do i = 1, nn
      s(i) = merge(1.0_dp, -1.0_dp, btest(mask, i - 1))
   end do
   best = max(best, nint(cut(s)))
end do
print '(a, i4)', 'maximum cut by enumeration:', best
! cvxpy 1.9.4 (CLARABEL): SDP bound 7.5
contains
   real(kind=dp) function cut(sides)
   real(kind=dp), intent(in) :: sides(:)
   cut = 0.25_dp*dot_product(sides, matmul(lap, sides))
   end function cut
end program sdp_maxcut
