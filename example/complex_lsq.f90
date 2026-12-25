!> Complex least squares: minimize ||A z - b||^2 over a complex vector z.  cvxfort lowers the
!> complex expressions to real ones as they are built (cvxpy's Complex2Real).
!> Run with: fpm run --example complex_lsq
program complex_lsq
use cvxfort
implicit none
integer, parameter :: m = 6, n = 3
complex(kind=dp) :: a(m, n), b(m)
complex(kind=dp), allocatable :: zv(:)
type(cexpr) :: z
type(problem) :: prob
integer :: j, k
do k = 1, n
   do j = 1, m
      a(j, k) = cmplx(cos(real(j + 2*k, dp)), sin(real(j*k, dp)), kind=dp)
   end do
end do
b = [(cmplx(j, -0.5_dp*j, kind=dp)/6.0_dp, j = 1, m)]
z = cvariable(n, name='z')
prob = problem(minimize(csum_squares((a .mm. z) - b)))
call prob%solve(verbose=.false.)
print '(a, a)', 'status: ', prob%status
print '(a, f12.6)', 'optimal value:', prob%value
zv = cvalue_vec(z)
do k = 1, n
   print '(a, i0, a, f10.6, sp, f10.6, a)', 'z(', k, ') = ', zv(k)%re, zv(k)%im, 'i'
end do
! cvxpy 1.9.4 (CLARABEL): value 2.351082, z = 0.198964+0.312027i 0.116875+0.229566i
! 0.169379+0.309675i
end program complex_lsq
