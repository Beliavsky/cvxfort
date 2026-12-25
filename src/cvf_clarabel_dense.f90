!> Small dense linear algebra for the PSD cone of the Clarabel solver: Cholesky factorization,
!> symmetric eigenvalues, SVD and the svec <-> matrix maps (translation of the helpers in
!> Clarabel.rs src/algebra/dense, Apache-2.0).  As in Clarabel.rs, matrices of order 1, 2 and 3
!> use the fixed-size algorithms of src/algebra/dense/fixed (eigenvalues: one Jacobi rotation
!> for order 2, Cardano's analytic method with a Jacobi fallback for order 3; SVD: two-sided
!> Jacobi rotations); larger matrices use a cyclic Jacobi method (eigenvalues) and one-sided
!> Jacobi rotations (SVD) in place of LAPACK syevr / gesdd.
module cvf_clarabel_dense
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
use cvf_kinds, only: dp
implicit none
private
public :: dense_cholesky, dense_eigvals_sym, dense_svd, svec_to_mat, mat_to_svec

real(kind=dp), parameter :: frac_1_sqrt_2 = 0.7071067811865475244_dp
real(kind=dp), parameter :: eps = epsilon(1.0_dp)

contains

!> lower Cholesky factor l of the symmetric positive definite a (only its lower triangle is
!> read); ok is false if a pivot is not positive
subroutine dense_cholesky(a, l, ok)
real(kind=dp), intent(in) :: a(:, :)
real(kind=dp), intent(out) :: l(:, :)
logical, intent(out) :: ok
integer :: n, j, k
real(kind=dp) :: t
n = size(a, 1)
l = 0.0_dp
ok = .true.
do j = 1, n
   t = a(j, j)
   do k = 1, j - 1
      t = t - l(j, k)**2
   end do
   if (.not. (t > 0.0_dp)) then
      ok = .false.
      return
   end if
   l(j, j) = sqrt(t)
   do k = j + 1, n
      l(k, j) = (a(k, j) - dot_product(l(k, 1:j - 1), l(j, 1:j - 1)))/l(j, j)
   end do
end do
end subroutine dense_cholesky

!> eigenvalues (ascending) of the symmetric matrix a by the cyclic Jacobi method
subroutine eigvals_jacobi(a, ev)
real(kind=dp), intent(in) :: a(:, :)
real(kind=dp), intent(out) :: ev(:)
real(kind=dp), allocatable :: b(:, :)
real(kind=dp) :: off, tot, theta, t, c, s, tau, apq, app, aqq, akp, akq
integer :: n, p, q, k, sweep, i, j
n = size(a, 1)
b = 0.5_dp*(a + transpose(a))
do sweep = 1, 100
   off = 0.0_dp
   tot = 0.0_dp
   do j = 1, n
      do i = 1, n
         if (i /= j) then
            off = off + b(i, j)**2
         else
            tot = tot + b(i, j)**2
         end if
      end do
   end do
   if (off == 0.0_dp .or. off <= tiny(1.0_dp)*(tot + 1.0_dp)) exit
   do p = 1, n - 1
      do q = p + 1, n
         apq = b(p, q)
         if (apq == 0.0_dp) cycle
         app = b(p, p)
         aqq = b(q, q)
         ! negligible off-diagonal entry (as in Numerical Recipes' jacobi)
         if (abs(app) + 100.0_dp*abs(apq) == abs(app) .and. &
             abs(aqq) + 100.0_dp*abs(apq) == abs(aqq)) then
            b(p, q) = 0.0_dp
            b(q, p) = 0.0_dp
            cycle
         end if
         theta = (aqq - app)/(2.0_dp*apq)
         t = sign(1.0_dp, theta)/(abs(theta) + sqrt(theta*theta + 1.0_dp))
         c = 1.0_dp/sqrt(t*t + 1.0_dp)
         s = t*c
         tau = s/(1.0_dp + c)
         b(p, p) = app - t*apq
         b(q, q) = aqq + t*apq
         b(p, q) = 0.0_dp
         b(q, p) = 0.0_dp
         do k = 1, n
            if (k == p .or. k == q) cycle
            akp = b(k, p)
            akq = b(k, q)
            b(k, p) = akp - s*(akq + tau*akp)
            b(k, q) = akq + s*(akp - tau*akq)
            b(p, k) = b(k, p)
            b(q, k) = b(k, q)
         end do
      end do
   end do
end do
do i = 1, n
   ev(i) = b(i, i)
end do
call sort_ascending(ev)
end subroutine eigvals_jacobi

subroutine sort_ascending(v)
real(kind=dp), intent(inout) :: v(:)
integer :: i, j
real(kind=dp) :: t
do i = 2, size(v)
   t = v(i)
   j = i - 1
   do while (j >= 1)
      if (v(j) <= t) exit
      v(j + 1) = v(j)
      j = j - 1
   end do
   v(j + 1) = t
end do
end subroutine sort_ascending

!> eigenvalues (ascending) of the symmetric matrix a, read from its upper triangle for orders
!> 1 to 3 (Clarabel.rs EigEngine::eigvals)
subroutine dense_eigvals_sym(a, ev)
real(kind=dp), intent(in) :: a(:, :)
real(kind=dp), intent(out) :: ev(:)
select case (size(a, 1))
case (0)
case (1)
   ev(1) = a(1, 1)
case (2)
   ev = eig2([a(1, 1), a(1, 2), a(2, 2)])
case (3)
   ev = eig3([a(1, 1), a(1, 2), a(2, 2), a(1, 3), a(2, 3), a(3, 3)])
   call sort_ascending(ev)
case default
   call eigvals_jacobi(a, ev)
end select
end subroutine dense_eigvals_sym

!> Jacobi rotation (c, s, t = tan) annihilating apq in [app apq; apq aqq]
!> (dense3x3/eigen.rs compute_jacobi_rotation)
pure subroutine jacobi_rotation(apq, app, aqq, c, s, t)
real(kind=dp), intent(in) :: apq, app, aqq
real(kind=dp), intent(out) :: c, s, t
real(kind=dp) :: diffdiag, d, theta, thetasq
if (apq == 0.0_dp) then
   c = 1.0_dp
   s = 0.0_dp
   t = 0.0_dp
   return
end if
diffdiag = aqq - app
if (abs(app) > abs(aqq)) then
   d = abs(app)
else
   d = abs(aqq)
end if
if (d < eps .or. abs(diffdiag) < eps*d) then
   ! diagonal elements nearly equal: 45 degrees
   c = frac_1_sqrt_2
   s = frac_1_sqrt_2
   t = 1.0_dp
else
   theta = diffdiag/(apq*2.0_dp)
   thetasq = theta*theta
   if (ieee_is_finite(thetasq)) then
      t = sign(1.0_dp, theta)/(abs(theta) + sqrt(1.0_dp + thetasq))
   else
      t = 0.5_dp/theta
   end if
   c = 1.0_dp/sqrt(1.0_dp + t*t)
   s = t*c
end if
end subroutine jacobi_rotation

!> eigenvalues (ascending) of the symmetric 2x2 matrix with packed upper triangle
!> h = [a11, a12, a22] by one Jacobi rotation (dense2x2/eigen.rs eig2)
pure function eig2(h) result(e)
real(kind=dp), intent(in) :: h(3)
real(kind=dp) :: e(2), c, s, t, tapq, e1, e2
call jacobi_rotation(h(2), h(1), h(3), c, s, t)
tapq = t*h(2)
e1 = h(1) - tapq
e2 = h(3) + tapq
if (e1 < e2) then
   e = [e1, e2]
else
   e = [e2, e1]
end if
end function eig2

!> eigenvalues of the symmetric 3x3 matrix with packed upper triangle
!> h = [a11, a12, a22, a13, a23, a33]: Cardano's analytic method, checked through the
!> analytic eigenvectors, else the Jacobi method (dense3x3/eigen.rs eigen_hybrid)
pure function eig3(h) result(w)
real(kind=dp), intent(in) :: h(6)
real(kind=dp) :: w(3)
w = eig3_analytic(h)
if (.not. eig3_vectors_ok(h, w)) w = eig3_jacobi(h)
end function eig3

!> eigenvalues of the symmetric 3x3 matrix by Cardano's method (eigvals_analytic)
pure function eig3_analytic(h) result(w)
real(kind=dp), intent(in) :: h(6)
real(kind=dp) :: w(3)
real(kind=dp), parameter :: c27_2 = 27.0_dp/2.0_dp, c27_4 = 27.0_dp/4.0_dp, &
   third = 1.0_dp/3.0_dp
real(kind=dp) :: sqrt3_inv, a11, a12, a22, a13, a23, a33, de, dd, ee, ff, m, c1, c0, p, q, &
   sqrt_p, phi, s, c, w0, w1, w2
sqrt3_inv = 1.0_dp/sqrt(3.0_dp)
a11 = h(1)
a12 = h(2)
a22 = h(3)
a13 = h(4)
a23 = h(5)
a33 = h(6)
de = a12*a23
dd = a12*a12
ee = a23*a23
ff = a13*a13
m = a11 + a22 + a33
c1 = (a11*(a22 + a33) + a22*a33) - (dd + ee + ff)
c0 = a33*dd + a11*ee + a22*ff - a11*a22*a33 - a13*de*2.0_dp
p = m*m - c1*3.0_dp
q = m*(p - c1*1.5_dp) - c27_2*c0
sqrt_p = sqrt(abs(p))
phi = ((c1*c1)*(p - c1)*0.25_dp + c0*(q + c27_4*c0))*27.0_dp
phi = third*atan2(sqrt(abs(phi)), q)
s = sqrt3_inv*sqrt_p*sin(phi)
c = sqrt_p*cos(phi)
w1 = third*(m - c)
w2 = w1 + s
w0 = w1 + c
w1 = w1 - s
w = [w1, w2, w0]
end function eig3_analytic

!> accuracy check of the analytic eigenvalues through their eigenvectors
!> (dense3x3/eigen.rs eigvecs_analytic)
pure logical function eig3_vectors_ok(h, w) result(ok)
real(kind=dp), intent(in) :: h(6), w(3)
real(kind=dp) :: dot_tol, wmax, wmaxsq, tol, cond, v1(3), v2(3), v3(3), av3(3), nv1, nv2
integer :: sidx(3)
ok = .false.
dot_tol = sqrt(eps)*(1.0_dp/256.0_dp)
sidx = sort3_idx(w)
wmax = abs(w(sidx(1)))
wmaxsq = wmax*wmax
if (wmax < 1.0_dp) then
   tol = eps*256.0_dp*wmaxsq
else
   tol = eps*256.0_dp*(wmaxsq*wmaxsq)
end if
cond = abs(w(sidx(1))/w(sidx(3)))
if (cond > 1.0_dp/sqrt(eps)) return
v1 = cross3([h(1) - w(sidx(1)), h(2), h(4)], [h(2), h(3) - w(sidx(1)), h(5)])
nv1 = sqrt(v1(1)*v1(1) + v1(2)*v1(2) + v1(3)*v1(3))
if (nv1 < tol) return
v2 = cross3([h(1) - w(sidx(2)), h(2), h(4)], [h(2), h(3) - w(sidx(2)), h(5)])
nv2 = sqrt(v2(1)*v2(1) + v2(2)*v2(2) + v2(3)*v2(3))
if (nv2 < tol) return
v1 = v1*(1.0_dp/nv1)
v2 = v2*(1.0_dp/nv2)
if (abs(dot3(v1, v2)) > dot_tol) return
v3 = cross3(v1, v2)
av3(1) = (h(1)*v3(1)) + (h(2)*v3(2)) + (h(4)*v3(3))
av3(2) = (h(2)*v3(1)) + (h(3)*v3(2)) + (h(5)*v3(3))
av3(3) = (h(4)*v3(1)) + (h(5)*v3(2)) + (h(6)*v3(3))
if (abs(dot3(av3, v1)) > dot_tol) return
if (abs(dot3(av3, v2)) > dot_tol) return
ok = .true.
end function eig3_vectors_ok

!> eigenvalues of the symmetric 3x3 matrix by Jacobi rotations of the largest off-diagonal
!> (dense3x3/eigen.rs eigen_jacobi, without eigenvectors)
pure function eig3_jacobi(h0) result(w)
real(kind=dp), intent(in) :: h0(6)
real(kind=dp) :: w(3), h(6), tol, maxoff, apq, app, aqq, c, s, t, tau, tapq, x1, x2
integer :: it, idx
h = h0
tol = eps*256.0_dp
do it = 1, 25
   idx = 2
   maxoff = abs(h(2))
   if (abs(h(4)) > maxoff) then
      idx = 4
      maxoff = abs(h(4))
   end if
   if (abs(h(5)) > maxoff) then
      idx = 5
      maxoff = abs(h(5))
   end if
   if (maxoff < tol) exit
   select case (idx)
   case (2)
      apq = h(2)
      app = h(1)
      aqq = h(3)
   case (4)
      apq = h(4)
      app = h(1)
      aqq = h(6)
   case default
      apq = h(5)
      app = h(3)
      aqq = h(6)
   end select
   call jacobi_rotation(apq, app, aqq, c, s, t)
   tau = s/(c + 1.0_dp)
   tapq = t*h(idx)
   select case (idx)
   case (2)
      x1 = h(4)
      x2 = h(5)
      h(4) = x1 - s*(x2 + tau*x1)
      h(5) = x2 + s*(x1 - tau*x2)
      h(1) = h(1) - tapq
      h(3) = h(3) + tapq
   case (4)
      x1 = h(2)
      x2 = h(5)
      h(2) = x1 - s*(x2 + tau*x1)
      h(5) = x2 + s*(x1 - tau*x2)
      h(1) = h(1) - tapq
      h(6) = h(6) + tapq
   case default
      x1 = h(2)
      x2 = h(4)
      h(2) = x1 - s*(x2 + tau*x1)
      h(4) = x2 + s*(x1 - tau*x2)
      h(3) = h(3) - tapq
      h(6) = h(6) + tapq
   end select
   h(idx) = 0.0_dp
end do
w = [h(1), h(3), h(6)]
end function eig3_jacobi

!> indices of v sorted by decreasing absolute value (dense3x3/eigen.rs sort3_idx)
pure function sort3_idx(v) result(idx)
real(kind=dp), intent(in) :: v(3)
integer :: idx(3)
real(kind=dp) :: a0, a1, a2
a0 = abs(v(1))
a1 = abs(v(2))
a2 = abs(v(3))
if (a0 > a1 .and. a0 > a2) then
   if (a1 > a2) then
      idx = [1, 2, 3]
   else
      idx = [1, 3, 2]
   end if
else if (a1 > a2) then
   if (a0 > a2) then
      idx = [2, 1, 3]
   else
      idx = [2, 3, 1]
   end if
else if (a0 > a1) then
   idx = [3, 1, 2]
else
   idx = [3, 2, 1]
end if
end function sort3_idx

pure function cross3(a, b) result(c)
real(kind=dp), intent(in) :: a(3), b(3)
real(kind=dp) :: c(3)
c(1) = a(2)*b(3) - a(3)*b(2)
c(2) = a(3)*b(1) - a(1)*b(3)
c(3) = a(1)*b(2) - a(2)*b(1)
end function cross3

pure real(kind=dp) function dot3(a, b)
real(kind=dp), intent(in) :: a(3), b(3)
dot3 = a(1)*b(1) + a(2)*b(2) + a(3)*b(3)
end function dot3

!> singular value decomposition a = u*diag(s)*v' of the square matrix a (singular values in
!> descending order); orders 1 to 3 as Clarabel.rs SVDEngine::factor
subroutine dense_svd(a, u, s, v)
real(kind=dp), intent(in) :: a(:, :)
real(kind=dp), intent(out) :: u(:, :), s(:), v(:, :)
select case (size(a, 1))
case (0)
case (1)
   u(1, 1) = 1.0_dp
   v(1, 1) = 1.0_dp
   s(1) = a(1, 1)
   if (s(1) < 0.0_dp) then
      s(1) = -s(1)
      u(1, 1) = -1.0_dp
   end if
case (2)
   call svd2(a, u, s, v)
case (3)
   call svd3(a, u, s, v)
case default
   call svd_jacobi(a, u, s, v)
end select
end subroutine dense_svd

!> 2x2 SVD by one two-sided Jacobi rotation (dense2x2/svd.rs)
subroutine svd2(a, u, s, v)
real(kind=dp), intent(in) :: a(2, 2)
real(kind=dp), intent(out) :: u(2, 2), s(2), v(2, 2)
real(kind=dp) :: cl, sl, cr, sr, d1, d2, absa, absb, t
call two_sided_rotation(a(1, 1), a(2, 1), a(1, 2), a(2, 2), cl, sl, cr, sr, d1, d2)
absa = abs(d1)
absb = abs(d2)
u(1, 1) = cl
u(2, 1) = -sl
u(1, 2) = sl
u(2, 2) = cl
v(1, 1) = cr
v(2, 1) = -sr
v(1, 2) = sr
v(2, 2) = cr
if (sign(1.0_dp, d1) < 0.0_dp) u(:, 1) = -u(:, 1)
if (sign(1.0_dp, d2) < 0.0_dp) u(:, 2) = -u(:, 2)
if (absa < absb) then
   t = absa
   absa = absb
   absb = t
   call swap_cols(u, 1, 2)
   call swap_cols(v, 1, 2)
end if
s = [absa, absb]
end subroutine svd2

!> 3x3 SVD by two-sided Jacobi rotations of the largest off-diagonal pair (dense3x3/svd.rs)
subroutine svd3(a0, u, s, v)
real(kind=dp), intent(in) :: a0(3, 3)
real(kind=dp), intent(out) :: u(3, 3), s(3), v(3, 3)
real(kind=dp) :: a(3, 3), tol, maxoff, off, cl, sl, cr, sr, d1, d2, d(3), t
real(kind=dp) :: apr, aqr, arp, arq
integer :: it, p, q, r, i
a = a0
u = 0.0_dp
v = 0.0_dp
do i = 1, 3
   u(i, i) = 1.0_dp
   v(i, i) = 1.0_dp
end do
tol = eps*256.0_dp
do it = 1, 25
   p = 1
   q = 2
   maxoff = abs(a(1, 2)) + abs(a(2, 1))
   off = abs(a(1, 3)) + abs(a(3, 1))
   if (off > maxoff) then
      p = 1
      q = 3
      maxoff = off
   end if
   off = abs(a(2, 3)) + abs(a(3, 2))
   if (off > maxoff) then
      p = 2
      q = 3
      maxoff = off
   end if
   if (maxoff < tol) exit
   call two_sided_rotation(a(p, p), a(q, p), a(p, q), a(q, q), cl, sl, cr, sr, d1, d2)
   a(p, p) = d1
   a(q, q) = d2
   r = 6 - p - q
   apr = a(p, r)
   aqr = a(q, r)
   arp = a(r, p)
   arq = a(r, q)
   a(p, r) = apr*cl - aqr*sl
   a(q, r) = aqr*cl + apr*sl
   a(r, p) = arp*cr - arq*sr
   a(r, q) = arq*cr + arp*sr
   a(p, q) = 0.0_dp
   a(q, p) = 0.0_dp
   call rotate_cols(u, p, q, cl, sl)
   call rotate_cols(v, p, q, cr, sr)
end do
! signs and descending order by absolute value (fix_order_and_signs_3x3)
d = [a(1, 1), a(2, 2), a(3, 3)]
do i = 1, 3
   if (sign(1.0_dp, d(i)) < 0.0_dp) u(:, i) = -u(:, i)
   d(i) = abs(d(i))
end do
if (d(1) < d(2)) then
   t = d(1)
   d(1) = d(2)
   d(2) = t
   call swap_cols(u, 1, 2)
   call swap_cols(v, 1, 2)
end if
if (d(1) < d(3)) then
   t = d(1)
   d(1) = d(3)
   d(3) = t
   call swap_cols(u, 1, 3)
   call swap_cols(v, 1, 3)
end if
if (d(2) < d(3)) then
   t = d(2)
   d(2) = d(3)
   d(3) = t
   call swap_cols(u, 2, 3)
   call swap_cols(v, 2, 3)
end if
s = d
end subroutine svd3

!> polar rotation symmetrizing [app apq; aqp aqq] followed by the Jacobi rotation
!> diagonalizing it (dense3x3/svd.rs compute_two_sided_rotation and compute_polar_2x2)
pure subroutine two_sided_rotation(app, aqp, apq, aqq, cl, sl, cr, sr, d1, d2)
real(kind=dp), intent(in) :: app, aqp, apq, aqq
real(kind=dp), intent(out) :: cl, sl, cr, sr, d1, d2
real(kind=dp) :: x, y, d, cp, sp, s11, s12, s22, cj, sj, t
x = app + aqq
y = aqp - apq
d = hypot_fast(x, y)
if (d == 0.0_dp) then
   cp = 1.0_dp
   sp = 0.0_dp
else
   cp = x/d
   sp = -y/d
end if
s11 = app*cp - aqp*sp
s22 = aqq*cp + apq*sp
s12 = apq*cp - aqq*sp
call jacobi_rotation(s12, s11, s22, cj, sj, t)
cr = cj
sr = sj
d1 = s11 - t*s12
d2 = s22 + t*s12
cl = cp*cj - sp*sj
sl = cp*sj + sp*cj
end subroutine two_sided_rotation

!> sqrt(x**2 + y**2) without overflow (dense3x3/svd.rs hypot_fast)
pure real(kind=dp) function hypot_fast(x0, y0) result(h)
real(kind=dp), intent(in) :: x0, y0
real(kind=dp) :: x, y, big, small, r
x = abs(x0)
y = abs(y0)
if (x > y) then
   big = x
   small = y
else
   big = y
   small = x
end if
if (small == 0.0_dp) then
   h = big
   return
end if
r = small/big
h = big*sqrt(1.0_dp + r*r)
end function hypot_fast

!> columns p and q of m rotated: m(:,p) = c*m(:,p) - s*m(:,q), m(:,q) = s*m(:,p) + c*m(:,q)
pure subroutine rotate_cols(m, p, q, c, s)
real(kind=dp), intent(inout) :: m(:, :)
integer, intent(in) :: p, q
real(kind=dp), intent(in) :: c, s
real(kind=dp) :: mip, miq
integer :: i
do i = 1, size(m, 1)
   mip = m(i, p)
   miq = m(i, q)
   m(i, p) = c*mip - s*miq
   m(i, q) = s*mip + c*miq
end do
end subroutine rotate_cols

pure subroutine swap_cols(m, i, j)
real(kind=dp), intent(inout) :: m(:, :)
integer, intent(in) :: i, j
real(kind=dp) :: t(size(m, 1))
t = m(:, i)
m(:, i) = m(:, j)
m(:, j) = t
end subroutine swap_cols

!> singular value decomposition a = u*diag(s)*v' of the square matrix a by one-sided Jacobi
!> rotations (singular values in descending order)
subroutine svd_jacobi(a, u, s, v)
real(kind=dp), intent(in) :: a(:, :)
real(kind=dp), intent(out) :: u(:, :), s(:), v(:, :)
real(kind=dp), allocatable :: w(:, :), tmp(:)
real(kind=dp) :: alpha, beta, gamma, zeta, t, c, sn, conv
integer :: n, i, j, k, sweep, idx(size(a, 2))
logical :: rotated
n = size(a, 2)
w = a
v = 0.0_dp
do i = 1, n
   v(i, i) = 1.0_dp
end do
do sweep = 1, 100
   rotated = .false.
   do i = 1, n - 1
      do j = i + 1, n
         alpha = sum(w(:, i)**2)
         beta = sum(w(:, j)**2)
         gamma = dot_product(w(:, i), w(:, j))
         if (gamma == 0.0_dp) cycle
         conv = abs(gamma)/sqrt(alpha*beta)
         if (conv <= 1.0e-15_dp) cycle
         rotated = .true.
         zeta = (beta - alpha)/(2.0_dp*gamma)
         t = sign(1.0_dp, zeta)/(abs(zeta) + sqrt(1.0_dp + zeta*zeta))
         c = 1.0_dp/sqrt(1.0_dp + t*t)
         sn = c*t
         tmp = w(:, i)
         w(:, i) = c*tmp - sn*w(:, j)
         w(:, j) = sn*tmp + c*w(:, j)
         tmp = v(:, i)
         v(:, i) = c*tmp - sn*v(:, j)
         v(:, j) = sn*tmp + c*v(:, j)
      end do
   end do
   if (.not. rotated) exit
end do
do i = 1, n
   s(i) = sqrt(sum(w(:, i)**2))
end do
! sort descending
do i = 1, n
   idx(i) = i
end do
do i = 2, n
   k = idx(i)
   j = i - 1
   do while (j >= 1)
      if (s(idx(j)) >= s(k)) exit
      idx(j + 1) = idx(j)
      j = j - 1
   end do
   idx(j + 1) = k
end do
s = s(idx)
v = v(:, idx)
w = w(:, idx)
do i = 1, n
   if (s(i) > 0.0_dp) then
      u(:, i) = w(:, i)/s(i)
   else
      u(:, i) = 0.0_dp
      u(i, i) = 1.0_dp
   end if
end do
end subroutine svd_jacobi

!> symmetric matrix from its scaled upper triangle (off-diagonals scaled by sqrt(2))
subroutine svec_to_mat(m, x)
real(kind=dp), intent(out) :: m(:, :)
real(kind=dp), intent(in) :: x(:)
integer :: row, col, idx
idx = 0
do col = 1, size(m, 2)
   do row = 1, col
      idx = idx + 1
      if (row == col) then
         m(row, col) = x(idx)
      else
         m(row, col) = x(idx)*frac_1_sqrt_2
         m(col, row) = x(idx)*frac_1_sqrt_2
      end if
   end do
end do
end subroutine svec_to_mat

!> scaled upper triangle of the (symmetrized) matrix m
subroutine mat_to_svec(x, m)
real(kind=dp), intent(out) :: x(:)
real(kind=dp), intent(in) :: m(:, :)
integer :: row, col, idx
idx = 0
do col = 1, size(m, 2)
   do row = 1, col
      idx = idx + 1
      if (row == col) then
         x(idx) = m(row, col)
      else
         x(idx) = (m(row, col) + m(col, row))*frac_1_sqrt_2
      end if
   end do
end do
end subroutine mat_to_svec

end module cvf_clarabel_dense
