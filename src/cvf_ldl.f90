!> Dense symmetric indefinite LDL' factorization with Bunch-Kaufman pivoting and the
!> decomposition P = scale (M1 M1' - M2 M2') that cvxpy uses to canonicalize quad_form.
!> Translated from
!>   LAPACK dsytf2 (lower triangle, unblocked Bunch-Kaufman; the blocked dsytrf calls it for
!>     matrices of order up to its block size), dlaev2 and the 2x2 case of dsteqr (the
!>     eigensystem of a 2x2 symmetric block as computed by numpy.linalg.eigh);
!>   scipy linalg/_decomp_ldl.py (ldl, _ldl_sanitize_ipiv, _ldl_get_d_and_l,
!>     _ldl_construct_tri_factor);
!>   cvxpy utilities/linalg.py (dense_ldl_decomp) and atoms/quad_form.py (decomp_quad, dense
!>     path).
!> The floating-point operations follow the reference implementations in order, so that the
!> factors (and the pivoting decisions, which for singular matrices depend on rounding) agree
!> with cvxpy 1.9.4 on scipy/OpenBLAS.
module cvf_ldl
use cvf_kinds, only: dp
implicit none
private
public :: sytf2_lower, ldl, dense_ldl_decomp, decomp_quad

contains

!> index of the first entry of largest absolute value (BLAS idamax), 0 for an empty vector
pure integer function idamax(x)
real(kind=dp), intent(in) :: x(:)
integer :: i
real(kind=dp) :: m
idamax = 0
if (size(x) == 0) return
idamax = 1
m = abs(x(1))
do i = 2, size(x)
   if (abs(x(i)) > m) then
      idamax = i
      m = abs(x(i))
   end if
end do
end function idamax

!> LAPACK dsytf2 with uplo = 'L': on exit the lower triangle of a holds D and the multipliers
!> of L, ipiv the interchanges (k > 0: 1x1 block with rows k and ipiv(k) interchanged;
!> ipiv(k) = ipiv(k+1) = -p < 0: 2x2 block with rows k+1 and p interchanged)
pure subroutine sytf2_lower(a, ipiv)
real(kind=dp), intent(inout) :: a(:, :)
integer, intent(out) :: ipiv(:)
real(kind=dp), parameter :: alpha = (1.0_dp + sqrt(17.0_dp))/8.0_dp
real(kind=dp) :: absakk, colmax, rowmax, t, d11, d22, d21, wk, wkp1, temp
integer :: n, k, kstep, imax, jmax, kp, kk, i, j
n = size(a, 1)
k = 1
do while (k <= n)
   kstep = 1
   absakk = abs(a(k, k))
   imax = k
   if (k < n) then
      imax = k + idamax(a(k+1:n, k))
      colmax = abs(a(imax, k))
   else
      colmax = 0.0_dp
   end if
   if (max(absakk, colmax) == 0.0_dp .or. absakk /= absakk) then
      kp = k
   else
      if (absakk >= alpha*colmax) then
         kp = k
      else
         jmax = k - 1 + idamax(a(imax, k:imax-1))
         rowmax = abs(a(imax, jmax))
         if (imax < n) then
            jmax = imax + idamax(a(imax+1:n, imax))
            rowmax = max(rowmax, abs(a(jmax, imax)))
         end if
         if (absakk >= alpha*colmax*(colmax/rowmax)) then
            kp = k
         else if (abs(a(imax, imax)) >= alpha*rowmax) then
            kp = imax
         else
            kp = imax
            kstep = 2
         end if
      end if
      kk = k + kstep - 1
      if (kp /= kk) then
         ! interchange rows and columns kk and kp in the trailing submatrix
         do i = kp + 1, n
            t = a(i, kk)
            a(i, kk) = a(i, kp)
            a(i, kp) = t
         end do
         do j = kk + 1, kp - 1
            t = a(j, kk)
            a(j, kk) = a(kp, j)
            a(kp, j) = t
         end do
         t = a(kk, kk)
         a(kk, kk) = a(kp, kp)
         a(kp, kp) = t
         if (kstep == 2) then
            t = a(k+1, k)
            a(k+1, k) = a(kp, k)
            a(kp, k) = t
         end if
      end if
      if (kstep == 1) then
         if (k < n) then
            ! rank-1 update (dsyr, lower) and scaling of the column
            d11 = 1.0_dp/a(k, k)
            do j = k + 1, n
               temp = -d11*a(j, k)
               do i = j, n
                  a(i, j) = a(i, j) + a(i, k)*temp
               end do
            end do
            a(k+1:n, k) = d11*a(k+1:n, k)
         end if
      else
         if (k < n - 1) then
            d21 = a(k+1, k)
            d11 = a(k+1, k+1)/d21
            d22 = a(k, k)/d21
            t = 1.0_dp/(d11*d22 - 1.0_dp)
            do j = k + 2, n
               wk = t*((d11*a(j, k) - a(j, k+1))/d21)
               wkp1 = t*((d22*a(j, k+1) - a(j, k))/d21)
               do i = j, n
                  a(i, j) = a(i, j) - a(i, k)*wk - a(i, k+1)*wkp1
               end do
               a(j, k) = wk
               a(j, k+1) = wkp1
            end do
         end if
      end if
   end if
   if (kstep == 1) then
      ipiv(k) = kp
   else
      ipiv(k) = -kp
      ipiv(k+1) = -kp
   end if
   k = k + kstep
end do
end subroutine sytf2_lower

!> scipy.linalg.ldl(a, lower=True): a = lu d lu' with lu the row-permuted unit lower
!> triangular factor and d block diagonal with 1x1 and 2x2 blocks
pure subroutine ldl(a, lu, d)
real(kind=dp), intent(in) :: a(:, :)
real(kind=dp), allocatable, intent(out) :: lu(:, :), d(:, :)
real(kind=dp), allocatable :: f(:, :), row(:)
integer, allocatable :: ipiv(:), swap(:), piv(:)
integer :: n, i, s, cs, blk
logical :: skip
n = size(a, 1)
f = a
allocate (ipiv(n), swap(n), piv(n))
call sytf2_lower(f, ipiv)
! _ldl_sanitize_ipiv
swap = [(i, i = 1, n)]
piv = 0
skip = .false.
do i = 1, n
   if (skip) then
      skip = .false.
      cycle
   end if
   if (ipiv(i) > 0) then
      swap(i) = ipiv(i)
      piv(i) = 1
   else
      swap(i+1) = -ipiv(i)
      piv(i) = 2
      skip = .true.
   end if
end do
! _ldl_get_d_and_l
allocate (d(n, n), lu(n, n))
d = 0.0_dp
lu = 0.0_dp
do i = 1, n
   d(i, i) = f(i, i)
   lu(i+1:n, i) = f(i+1:n, i)
   lu(i, i) = 1.0_dp
end do
i = 1
do while (i <= n)
   blk = piv(i)
   if (blk == 2) then
      d(i+1, i) = f(i+1, i)
      d(i, i+1) = f(i+1, i)
      lu(i+1, i) = 0.0_dp
   end if
   i = i + blk
end do
! _ldl_construct_tri_factor
do i = n, 1, -1
   s = swap(i)
   if (s /= i) then
      cs = i
      if (piv(i) == 0) cs = i - 1
      row = lu(s, cs:n)
      lu(s, cs:n) = lu(i, cs:n)
      lu(i, cs:n) = row
   end if
end do
end subroutine ldl

!> LAPACK dlaev2: eigenvalues rt1 (larger in absolute value) and rt2 of [[a, b], [b, c]]
!> and the unit eigenvector (cs1, sn1) of rt1
pure subroutine dlaev2(a, b, c, rt1, rt2, cs1, sn1)
real(kind=dp), intent(in) :: a, b, c
real(kind=dp), intent(out) :: rt1, rt2, cs1, sn1
real(kind=dp) :: sm, df, adf, tb, ab, acmx, acmn, rt, cs, ct, tn
integer :: sgn1, sgn2
sm = a + c
df = a - c
adf = abs(df)
tb = b + b
ab = abs(tb)
if (abs(a) > abs(c)) then
   acmx = a
   acmn = c
else
   acmx = c
   acmn = a
end if
if (adf > ab) then
   rt = adf*sqrt(1.0_dp + (ab/adf)**2)
else if (adf < ab) then
   rt = ab*sqrt(1.0_dp + (adf/ab)**2)
else
   rt = ab*sqrt(2.0_dp)
end if
if (sm < 0.0_dp) then
   rt1 = 0.5_dp*(sm - rt)
   sgn1 = -1
   rt2 = (acmx/rt1)*acmn - (b/rt1)*b
else if (sm > 0.0_dp) then
   rt1 = 0.5_dp*(sm + rt)
   sgn1 = 1
   rt2 = (acmx/rt1)*acmn - (b/rt1)*b
else
   rt1 = 0.5_dp*rt
   rt2 = -0.5_dp*rt
   sgn1 = 1
end if
if (df >= 0.0_dp) then
   cs = df + rt
   sgn2 = 1
else
   cs = df - rt
   sgn2 = -1
end if
if (abs(cs) > ab) then
   ct = -tb/cs
   sn1 = 1.0_dp/sqrt(1.0_dp + ct*ct)
   cs1 = ct*sn1
else if (ab == 0.0_dp) then
   cs1 = 1.0_dp
   sn1 = 0.0_dp
else
   tn = -cs/tb
   cs1 = 1.0_dp/sqrt(1.0_dp + tn*tn)
   sn1 = tn*cs1
end if
if (sgn1 == sgn2) then
   tn = cs1
   cs1 = -sn1
   sn1 = tn
end if
end subroutine dlaev2

!> eigenvalues (ascending) and eigenvectors of [[a, b], [b, c]] as numpy.linalg.eigh
!> computes them (LAPACK dsyevd -> dsteqr on a 2x2 tridiagonal matrix)
pure subroutine eigh2(a, b, c, w, z)
real(kind=dp), intent(in) :: a, b, c
real(kind=dp), intent(out) :: w(2), z(2, 2)
real(kind=dp) :: rt1, rt2, cs, sn, t, col(2)
real(kind=dp), parameter :: eps = epsilon(1.0_dp)/2.0_dp   ! LAPACK dlamch('E')
if (abs(b) == 0.0_dp .or. abs(b) <= sqrt(abs(a))*sqrt(abs(c))*eps) then
   w = [a, c]
   z = reshape([1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [2, 2])
else
   call dlaev2(a, b, c, rt1, rt2, cs, sn)
   w = [rt1, rt2]
   z = reshape([cs, sn, -sn, cs], [2, 2])
end if
if (w(2) < w(1)) then
   t = w(1)
   w(1) = w(2)
   w(2) = t
   col = z(:, 1)
   z(:, 1) = z(:, 2)
   z(:, 2) = col
end if
end subroutine eigh2

!> cvxpy's dense_ldl_decomp: a = lu diag(dv) lu', the 2x2 blocks of the Bunch-Kaufman D
!> diagonalized and their eigenvectors absorbed into the pairs of columns of lu
pure subroutine dense_ldl_decomp(a, dv, lu)
real(kind=dp), intent(in) :: a(:, :)
real(kind=dp), allocatable, intent(out) :: dv(:), lu(:, :)
real(kind=dp), allocatable :: d(:, :), li(:), li1(:)
real(kind=dp) :: w(2), z(2, 2)
integer :: n, i
n = size(a, 1)
call ldl(a, lu, d)
allocate (dv(n))
do i = 1, n
   dv(i) = d(i, i)
end do
do i = 1, n - 1
   if (d(i+1, i) /= 0.0_dp) then
      call eigh2(d(i, i), d(i+1, i), d(i+1, i+1), w, z)
      dv(i) = w(1)
      dv(i+1) = w(2)
      li = lu(:, i)
      li1 = lu(:, i+1)
      lu(:, i) = li*z(1, 1) + li1*z(2, 1)
      lu(:, i+1) = li*z(1, 2) + li1*z(2, 2)
   end if
end do
end subroutine dense_ldl_decomp

!> cvxpy's decomp_quad for a dense symmetric p: p = scale (m1 m1' - m2 m2'), with scale the
!> largest absolute pivot and pivots below 1e6 eps (relative to scale) dropped
pure subroutine decomp_quad(p, scale, m1, m2)
real(kind=dp), intent(in) :: p(:, :)
real(kind=dp), intent(out) :: scale
real(kind=dp), allocatable, intent(out) :: m1(:, :), m2(:, :)
real(kind=dp), allocatable :: dv(:), lu(:, :)
real(kind=dp), parameter :: cond = 1.0e6_dp*epsilon(1.0_dp)
integer :: n, i, k1, k2
n = size(p, 1)
if (n == 0) then
   scale = 0.0_dp
   allocate (m1(0, 0), m2(0, 0))
   return
end if
call dense_ldl_decomp(p, dv, lu)
scale = maxval(abs(dv))
if (scale /= 0.0_dp) dv = dv/scale
allocate (m1(n, count(dv > cond)), m2(n, count(dv < -cond)))
k1 = 0
k2 = 0
do i = 1, n
   if (dv(i) > cond) then
      k1 = k1 + 1
      m1(:, k1) = lu(:, i)*sqrt(dv(i))
   else if (dv(i) < -cond) then
      k2 = k2 + 1
      m2(:, k2) = lu(:, i)*sqrt(-dv(i))
   end if
end do
end subroutine decomp_quad

end module cvf_ldl
