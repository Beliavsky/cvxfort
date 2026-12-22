!> Coefficient extraction: the affine map vec(e) = A x + b of an affine expression in the
!> stacked variable vector x, and the quadratic form of a quadratic objective.  This is the
!> native backend replacing cvxpy's lin_ops/ (lin_op trees, canon_backend.py, the SciPy and
!> C++ cvxcore backends) and utilities/coeff_extractor.py.
!>
!> Each affine node kind contributes, for each argument i, a sparse matrix L_i with
!> vec(node) = sum_i L_i vec(arg_i) (plus constants); coefficients are propagated bottom-up
!> as sparse matrices with nx + 1 columns, the last one holding the constant (cvxpy's
!> convention).  Constant subtrees are evaluated numerically.  Variables with a symmetric
!> attribute are represented by their upper triangle (cvxpy's CvxAttr2Constr), so their
!> block is upper_tri_to_full(n).
!>
!> Parameters (cvxpy's parametrized coefficient tensor of lin_ops/cvxcore): when the var_map
!> lists parameters (build_var_map(..., params=...)), parameters are not evaluated but kept
!> symbolic.  The coefficients then have (np + 1) slices of ncol + 1 columns side by side:
!> slice 0 is the part independent of the parameters and slice s (s = 1..np) the coefficient
!> of entry s of the stacked parameter vector theta, so that [A b](theta) = S_0 + sum_s
!> theta_s S_s.  This is exact for DPP expressions, in which every product has a
!> parameter-free factor.
module cvf_linop
use cvf_kinds, only: dp, raise_error, cvf_value_error, cvf_type_error, cvf_not_implemented
use cvf_sparse, only: csc_matrix, csc_from_triplets, csc_nnz, csc_to_dense, csc_from_dense
use cvf_expression
implicit none
private

public :: var_map, build_var_map, affine_coeffs, quad_coeffs, csc_matmul, csc_add, &
   csc_scale, csc_select_cols, csc_get_triplets, upper_tri_to_full, csc_kron_eye, &
   slice_triplets, quad_coeffs_param, strip_add

!> offsets of the variables (and, for quadratic objectives, of the quadratic terms) in x
type :: var_map
   integer :: nx = 0                   !< length of x
   integer :: ncol = 0                 !< columns besides the constant: nx (+ quad dummies)
   integer, allocatable :: off(:)      !< off(node id): 0-based offset, -1 if not in x
   integer, allocatable :: vars(:)     !< variable node ids in order
   integer :: np = 0                   !< length of the parameter vector theta (0: evaluate)
   integer, allocatable :: poff(:)     !< poff(node id): 0-based offset of a parameter in theta
end type var_map

!> growable (row, column, slice, value) list: coefficients of the parameter slices
type :: slice_triplets
   integer :: n = 0
   integer, allocatable :: r(:), c(:), s(:)
   real(kind=dp), allocatable :: v(:)
end type slice_triplets

!> growable triplet list
type :: triplets
   integer :: n = 0
   integer, allocatable :: r(:), c(:)
   real(kind=dp), allocatable :: v(:)
end type triplets

contains

! ================================ sparse helpers =========================================

recursive subroutine trip_add(t, i, j, v)
type(triplets), intent(inout) :: t
integer, intent(in) :: i, j
real(kind=dp), intent(in) :: v
integer, allocatable :: ti(:)
real(kind=dp), allocatable :: tv(:)
integer :: cap
if (.not. allocated(t%r)) then
   allocate (t%r(64), t%c(64), t%v(64))
end if
if (t%n == size(t%r)) then
   cap = 2*t%n
   allocate (ti(cap))
   ti(1:t%n) = t%r(1:t%n)
   call move_alloc(ti, t%r)
   allocate (ti(cap))
   ti(1:t%n) = t%c(1:t%n)
   call move_alloc(ti, t%c)
   allocate (tv(cap))
   tv(1:t%n) = t%v(1:t%n)
   call move_alloc(tv, t%v)
end if
t%n = t%n + 1
t%r(t%n) = i
t%c(t%n) = j
t%v(t%n) = v
end subroutine trip_add

recursive function trip_csc(t, m, n) result(a)
type(triplets), intent(in) :: t
integer, intent(in) :: m, n
type(csc_matrix) :: a
if (t%n == 0) then
   a = csc_from_triplets(m, n, [integer ::], [integer ::], [real(kind=dp) ::])
else
   a = csc_from_triplets(m, n, t%r(1:t%n), t%c(1:t%n), t%v(1:t%n))
end if
end function trip_csc

!> triplets (row, col, value) of the stored entries
recursive subroutine csc_get_triplets(a, r, c, v)
type(csc_matrix), intent(in) :: a
integer, allocatable, intent(out) :: r(:), c(:)
real(kind=dp), allocatable, intent(out) :: v(:)
integer :: j, k, nz
nz = csc_nnz(a)
allocate (r(nz), c(nz), v(nz))
do j = 1, a%n
   do k = a%colptr(j), a%colptr(j + 1) - 1
      r(k) = a%rowval(k)
      c(k) = j
      v(k) = a%nzval(k)
   end do
end do
end subroutine csc_get_triplets

!> append (i, j, slice sl, v) to a slice triplet list
recursive subroutine strip_add(t, i, j, sl, v)
type(slice_triplets), intent(inout) :: t
integer, intent(in) :: i, j, sl
real(kind=dp), intent(in) :: v
integer, allocatable :: ti(:)
real(kind=dp), allocatable :: tv(:)
integer :: cap
if (.not. allocated(t%r)) then
   allocate (t%r(64), t%c(64), t%s(64), t%v(64))
end if
if (t%n == size(t%r)) then
   cap = 2*t%n
   allocate (ti(cap))
   ti(1:t%n) = t%r(1:t%n)
   call move_alloc(ti, t%r)
   allocate (ti(cap))
   ti(1:t%n) = t%c(1:t%n)
   call move_alloc(ti, t%c)
   allocate (ti(cap))
   ti(1:t%n) = t%s(1:t%n)
   call move_alloc(ti, t%s)
   allocate (tv(cap))
   tv(1:t%n) = t%v(1:t%n)
   call move_alloc(tv, t%v)
end if
t%n = t%n + 1
t%r(t%n) = i
t%c(t%n) = j
t%s(t%n) = sl
t%v(t%n) = v
end subroutine strip_add

!> sparse product a*b
recursive function csc_matmul(a, b) result(c)
type(csc_matrix), intent(in) :: a, b
type(csc_matrix) :: c
real(kind=dp), allocatable :: acc(:)
integer, allocatable :: mark(:), rows(:), ri(:)
real(kind=dp), allocatable :: rv(:)
integer :: j, k, kk, i, cnt, nz, cap
if (a%n /= b%m) call raise_error(cvf_value_error, 'csc_matmul: dimension mismatch')
allocate (acc(a%m), mark(a%m), rows(a%m))
mark = 0
c%m = a%m
c%n = b%n
allocate (c%colptr(b%n + 1))
cap = max(16, csc_nnz(a) + csc_nnz(b))
allocate (ri(cap), rv(cap))
nz = 0
c%colptr(1) = 1
do j = 1, b%n
   cnt = 0
   do k = b%colptr(j), b%colptr(j + 1) - 1
      do kk = a%colptr(b%rowval(k)), a%colptr(b%rowval(k) + 1) - 1
         i = a%rowval(kk)
         if (mark(i) /= j) then
            mark(i) = j
            cnt = cnt + 1
            rows(cnt) = i
            acc(i) = 0.0_dp
         end if
         acc(i) = acc(i) + a%nzval(kk)*b%nzval(k)
      end do
   end do
   call sort_int(rows(1:cnt))
   if (nz + cnt > cap) then
      cap = max(2*cap, nz + cnt)
      call grow(ri, rv, cap, nz)
   end if
   do k = 1, cnt
      nz = nz + 1
      ri(nz) = rows(k)
      rv(nz) = acc(rows(k))
   end do
   c%colptr(j + 1) = nz + 1
end do
c%rowval = ri(1:nz)
c%nzval = rv(1:nz)
end function csc_matmul

recursive subroutine grow(ri, rv, cap, nz)
integer, allocatable, intent(inout) :: ri(:)
real(kind=dp), allocatable, intent(inout) :: rv(:)
integer, intent(in) :: cap, nz
integer, allocatable :: ti(:)
real(kind=dp), allocatable :: tv(:)
allocate (ti(cap), tv(cap))
ti(1:nz) = ri(1:nz)
tv(1:nz) = rv(1:nz)
call move_alloc(ti, ri)
call move_alloc(tv, rv)
end subroutine grow

!> insertion sort for short lists, else a simple merge sort through recursion
recursive subroutine sort_int(a)
integer, intent(inout) :: a(:)
integer :: i, j, t, n, h
integer, allocatable :: b(:)
n = size(a)
if (n < 32) then
   do i = 2, n
      t = a(i)
      j = i - 1
      do while (j >= 1)
         if (a(j) <= t) exit
         a(j + 1) = a(j)
         j = j - 1
      end do
      a(j + 1) = t
   end do
   return
end if
h = n/2
call sort_int(a(1:h))
call sort_int(a(h + 1:n))
b = a
i = 1
j = h + 1
do t = 1, n
   if (j > n) then
      a(t) = b(i)
      i = i + 1
   else if (i > h) then
      a(t) = b(j)
      j = j + 1
   else if (b(i) <= b(j)) then
      a(t) = b(i)
      i = i + 1
   else
      a(t) = b(j)
      j = j + 1
   end if
end do
end subroutine sort_int

!> alpha*a + beta*b
recursive function csc_add(a, b, alpha, beta) result(c)
type(csc_matrix), intent(in) :: a, b
real(kind=dp), intent(in), optional :: alpha, beta
type(csc_matrix) :: c
integer, allocatable :: r1(:), c1(:), r2(:), c2(:)
real(kind=dp), allocatable :: v1(:), v2(:)
real(kind=dp) :: al, be
al = 1.0_dp
be = 1.0_dp
if (present(alpha)) al = alpha
if (present(beta)) be = beta
call csc_get_triplets(a, r1, c1, v1)
call csc_get_triplets(b, r2, c2, v2)
c = csc_from_triplets(a%m, a%n, [r1, r2], [c1, c2], [al*v1, be*v2])
end function csc_add

recursive function csc_scale(a, s) result(c)
type(csc_matrix), intent(in) :: a
real(kind=dp), intent(in) :: s
type(csc_matrix) :: c
c = a
c%nzval = s*c%nzval
end function csc_scale

!> columns j1..j2 of a
recursive function csc_select_cols(a, j1, j2) result(c)
type(csc_matrix), intent(in) :: a
integer, intent(in) :: j1, j2
type(csc_matrix) :: c
integer :: p1, p2
c%m = a%m
c%n = j2 - j1 + 1
p1 = a%colptr(j1)
p2 = a%colptr(j2 + 1) - 1
c%colptr = a%colptr(j1:j2 + 1) - p1 + 1
c%rowval = a%rowval(p1:p2)
c%nzval = a%nzval(p1:p2)
end function csc_select_cols

!> kron(I_n, a) (left = .true.) or kron(a, I_n)
recursive function csc_kron_eye(a, n, left) result(c)
type(csc_matrix), intent(in) :: a
integer, intent(in) :: n
logical, intent(in) :: left
type(csc_matrix) :: c
type(triplets) :: t
integer, allocatable :: r(:), cc(:)
real(kind=dp), allocatable :: v(:)
integer :: k, l
call csc_get_triplets(a, r, cc, v)
do l = 1, n
   do k = 1, size(r)
      if (left) then
         call trip_add(t, (l - 1)*a%m + r(k), (l - 1)*a%n + cc(k), v(k))
      else
         call trip_add(t, (r(k) - 1)*n + l, (cc(k) - 1)*n + l, v(k))
      end if
   end do
end do
c = trip_csc(t, a%m*n, a%n*n)
end function csc_kron_eye

!> the n^2 x n(n+1)/2 matrix filling a symmetric matrix (column-major) from its upper
!> triangle listed row by row (cvxpy's upper_tri_to_full)
recursive function upper_tri_to_full(n) result(a)
integer, intent(in) :: n
type(csc_matrix) :: a
type(triplets) :: t
integer :: i, j, k
k = 0
do i = 1, n
   do j = i, n
      k = k + 1
      call trip_add(t, (j - 1)*n + i, k, 1.0_dp)
      if (i /= j) call trip_add(t, (i - 1)*n + j, k, 1.0_dp)
   end do
end do
a = trip_csc(t, n*n, n*(n + 1)/2)
end function upper_tri_to_full

!> nonzero triplets of a constant node (or of the value of a constant subtree)
recursive subroutine const_triplets(id, r, c, v, m, n)
integer, intent(in) :: id
integer, allocatable, intent(out) :: r(:), c(:)
real(kind=dp), allocatable, intent(out) :: v(:)
integer, intent(out) :: m, n
real(kind=dp), allocatable :: d(:, :)
if (pool(id)%kind == k_constant .and. pool(id)%sparse) then
   call csc_get_triplets(pool(id)%sdata, r, c, v)
   m = pool(id)%sdata%m
   n = pool(id)%sdata%n
else
   d = evaluate(id)
   m = size(d, 1)
   n = size(d, 2)
   call csc_get_triplets(csc_from_dense(d), r, c, v)
end if
end subroutine const_triplets

!> triplets of the constant operand id, or of cval when present
recursive subroutine data_triplets(id, r, c, v, m, n, cval)
integer, intent(in) :: id
integer, allocatable, intent(out) :: r(:), c(:)
real(kind=dp), allocatable, intent(out) :: v(:)
integer, intent(out) :: m, n
real(kind=dp), intent(in), optional :: cval(:, :)
if (present(cval)) then
   m = size(cval, 1)
   n = size(cval, 2)
   call csc_get_triplets(csc_from_dense(cval), r, c, v)
else
   call const_triplets(id, r, c, v, m, n)
end if
end subroutine data_triplets

! ================================ variable map ===========================================

!> offsets of the variables in vars (in order, each of size leaf_size) and, if quad present,
!> of the quadratic terms quad (after the variables)
!> and, if params present, the offsets of the parameters in theta (kept symbolic)
recursive function build_var_map(vars, quad, params) result(vm)
integer, intent(in) :: vars(:)
integer, intent(in), optional :: quad(:), params(:)
type(var_map) :: vm
integer :: i, off
allocate (vm%off(npool))
vm%off = -1
off = 0
do i = 1, size(vars)
   vm%off(vars(i)) = off
   off = off + leaf_size(vars(i))
end do
vm%nx = off
vm%vars = vars
if (present(quad)) then
   do i = 1, size(quad)
      vm%off(quad(i)) = off
      off = off + pool(quad(i))%rows*pool(quad(i))%cols
   end do
end if
vm%ncol = off
allocate (vm%poff(npool))
vm%poff = -1
vm%np = 0
if (present(params)) then
   do i = 1, size(params)
      vm%poff(params(i)) = vm%np
      vm%np = vm%np + pool(params(i))%rows*pool(params(i))%cols
   end do
end if
end function build_var_map

! ================================ affine coefficients ====================================

!> the (size(e) x (ncol + 1)) matrix [A b] with vec(e) = A x + b; with symbolic parameters
!> (vm%np > 0) the (np + 1) slices of it side by side (see the module header)
recursive function affine_coeffs(id, vm) result(a)
integer, intent(in) :: id
type(var_map), intent(in) :: vm
type(csc_matrix) :: a
type(csc_matrix) :: l, ai, dc, xc
type(triplets) :: t
integer :: k, i, m, ncp, wid, na, off, jd, s, j, nsl, md, nd
integer, allocatable :: arg(:), r(:), c(:), cnt(:), start(:), ord(:), rr(:), cc(:)
real(kind=dp), allocatable :: d(:), v(:), cval(:, :), vv(:)
logical :: first, c1, c2
k = pool(id)%kind
m = pool(id)%rows*pool(id)%cols
ncp = vm%ncol + 1
wid = ncp*(vm%np + 1)
select case (k)
case (k_variable)
   if (id > size(vm%off)) call raise_error(cvf_value_error, 'variable not in the problem')
   off = vm%off(id)
   if (off < 0) call raise_error(cvf_value_error, 'variable not in the problem')
   if (has_dim_reducing_attr(id)) then
      l = upper_tri_to_full(pool(id)%rows)
      call shift_cols(l, off, wid, a)
   else
      do i = 1, m
         call trip_add(t, i, off + i, 1.0_dp)
      end do
      a = trip_csc(t, m, wid)
   end if
   return
case (k_quad_symbolic)
   off = -1
   if (id <= size(vm%off)) off = vm%off(id)
   if (off < 0) call raise_error(cvf_value_error, &
      'quadratic term outside the objective: problem is not a QP')
   do i = 1, m
      call trip_add(t, i, off + i, 1.0_dp)
   end do
   a = trip_csc(t, m, wid)
   return
case (k_parameter)
   if (vm%np > 0) then
      off = -1
      if (id <= size(vm%poff)) off = vm%poff(id)
      if (off < 0) call raise_error(cvf_value_error, 'parameter not in the problem')
      do i = 1, m
         call trip_add(t, i, (off + i)*ncp + ncp, 1.0_dp)
      end do
      a = trip_csc(t, m, wid)
      return
   end if
end select
if (k <= k_constant .or. is_constant_id(id)) then
   if (vm%np == 0 .or. .not. has_param_id(id)) then
      d = vecf(evaluate(id))
      do i = 1, m
         call trip_add(t, i, ncp, d(i))
      end do
      a = trip_csc(t, m, wid)
      return
   end if
end if
if (k >= k_first_atom) call raise_error(cvf_type_error, 'atom '//kind_name(k)// &
   ' must be canonicalized before coefficient extraction')
arg = pool(id)%args
na = size(arg)
if (na == 2 .and. (k == k_multiply .or. k == k_matmul .or. k == k_kron .or. &
   k == k_conv .or. k == k_div)) then
   ! the constant (data) operand jd enters through L
   c1 = is_constant_id(arg(1))
   c2 = is_constant_id(arg(2))
   if (c1 .and. c2) then
      ! both without variables (some parameter inside): the data operand is the
      ! parameter-free one
      jd = 2
      if (.not. has_param_id(arg(1))) jd = 1
      if (k == k_div) jd = 2
   else if (c1) then
      jd = 1
   else if (c2) then
      jd = 2
   else
      call raise_error(cvf_type_error, 'product of two non-constant expressions is not affine')
   end if
   if (k == k_div .and. jd /= 2) call raise_error(cvf_type_error, &
      'division by a non-constant expression is not affine')
   i = 3 - jd
   if (vm%np == 0 .or. .not. has_param_id(arg(jd))) then
      a = csc_matmul(arg_map(id, i), affine_coeffs(arg(i), vm))
      return
   end if
   ! parametrized data operand D: L(theta) = L(D_0) + sum_s theta_s L(D_s); the other
   ! factor must be parameter-free (DPP)
   if (k == k_div) call raise_error(cvf_type_error, &
      'problem is not DPP: parameter in a denominator')
   if (has_param_id(arg(i))) call raise_error(cvf_type_error, &
      'problem is not DPP: product of two parametrized expressions')
   dc = affine_coeffs(arg(jd), vm)
   xc = affine_coeffs(arg(i), vm)
   md = pool(arg(jd))%rows
   nd = pool(arg(jd))%cols
   call csc_get_triplets(dc, r, c, v)
   nsl = vm%np + 1
   allocate (cnt(0:nsl), start(0:nsl), ord(size(r)))
   cnt = 0
   do j = 1, size(r)
      s = (c(j) - 1)/ncp
      cnt(s) = cnt(s) + 1
   end do
   start(0) = 1
   do s = 1, nsl
      start(s) = start(s - 1) + cnt(s - 1)
   end do
   cnt(0:nsl - 1) = start(0:nsl - 1)
   do j = 1, size(r)
      s = (c(j) - 1)/ncp
      ord(cnt(s)) = j
      cnt(s) = cnt(s) + 1
   end do
   allocate (cval(md, nd))
   do s = 0, nsl - 1
      if (start(s + 1) == start(s)) cycle
      cval = 0.0_dp
      do j = start(s), start(s + 1) - 1
         cval(mod(r(ord(j)) - 1, md) + 1, (r(ord(j)) - 1)/md + 1) = v(ord(j))
      end do
      ai = csc_matmul(arg_map(id, i, cval), xc)
      call csc_get_triplets(ai, rr, cc, vv)
      do j = 1, size(rr)
         call trip_add(t, rr(j), cc(j) + s*ncp, vv(j))
      end do
   end do
   a = trip_csc(t, m, wid)
   return
end if
first = .true.
do i = 1, na
   l = arg_map(id, i)
   ai = csc_matmul(l, affine_coeffs(arg(i), vm))
   if (first) then
      a = ai
      first = .false.
   else
      a = csc_add(a, ai)
   end if
end do
if (first) a = trip_csc(t, m, wid)
end function affine_coeffs

!> place the columns of l at offset off in an (l%m x ncol) matrix
recursive subroutine shift_cols(l, off, ncol, a)
type(csc_matrix), intent(in) :: l
integer, intent(in) :: off, ncol
type(csc_matrix), intent(out) :: a
integer, allocatable :: r(:), c(:)
real(kind=dp), allocatable :: v(:)
call csc_get_triplets(l, r, c, v)
a = csc_from_triplets(l%m, ncol, r, c + off, v)
end subroutine shift_cols

!> L_i: vec(node) = sum_i L_i vec(arg_i) for the affine node id
!> (cval: value of the constant operand of a product, instead of its current value)
recursive function arg_map(id, i, cval) result(l)
integer, intent(in) :: id, i
real(kind=dp), intent(in), optional :: cval(:, :)
type(csc_matrix) :: l
type(triplets) :: t
integer :: k, m, n, ma, na, mo, j, p, q, r, c, off, kk, ii, jj, cm, cn
integer, allocatable :: arg(:), ri(:), ci(:)
real(kind=dp), allocatable :: d(:), vi(:)
real(kind=dp), allocatable :: cv(:, :)
k = pool(id)%kind
m = pool(id)%rows
n = pool(id)%cols
mo = m*n
arg = pool(id)%args
ma = pool(arg(i))%rows
na = pool(arg(i))%cols
select case (k)
case (k_add)
   if (ma*na == 1 .and. mo /= 1) then
      do j = 1, mo
         call trip_add(t, j, 1, 1.0_dp)
      end do
   else
      do j = 1, mo
         call trip_add(t, j, j, 1.0_dp)
      end do
   end if
case (k_neg)
   do j = 1, mo
      call trip_add(t, j, j, -1.0_dp)
   end do
case (k_multiply, k_div)
   if (present(cval)) then
      cv = cval
   else
      cv = evaluate(arg(3 - i))
   end if
   d = vecf(cv)
   if (k == k_div) d = 1.0_dp/d
   if (size(d) == 1) then
      do j = 1, mo
         call trip_add(t, j, merge(1, j, ma*na == 1), d(1))
      end do
   else if (ma*na == 1) then
      do j = 1, mo
         call trip_add(t, j, 1, d(j))
      end do
   else
      do j = 1, mo
         call trip_add(t, j, j, d(j))
      end do
   end if
case (k_matmul)
   call data_triplets(arg(3 - i), ri, ci, vi, cm, cn, cval)
   if (i == 2) then
      ! C (m x k) @ X (k x n): kron(I_n, C)
      do c = 1, n
         do j = 1, size(ri)
            call trip_add(t, (c - 1)*m + ri(j), (c - 1)*ma + ci(j), vi(j))
         end do
      end do
   else
      ! X (m x k) @ C (k x n): kron(C^T, I_m); C entry (jj, c) multiplies X(:, jj)
      do j = 1, size(ri)
         do r = 1, m
            call trip_add(t, (ci(j) - 1)*m + r, (ri(j) - 1)*m + r, vi(j))
         end do
      end do
   end if
case (k_index)
   do j = 1, mo
      call trip_add(t, j, pool(id)%ipar(j), 1.0_dp)
   end do
case (k_transpose)
   ! out (r, c) = arg (c, r); out is m x n, arg is n x m
   do c = 1, n
      do r = 1, m
         call trip_add(t, (c - 1)*m + r, (r - 1)*n + c, 1.0_dp)
      end do
   end do
case (k_reshape)
   do j = 1, mo
      call trip_add(t, j, j, 1.0_dp)
   end do
case (k_promote)
   do j = 1, mo
      call trip_add(t, j, 1, 1.0_dp)
   end do
case (k_sum)
   select case (pool(id)%ipar(1))
   case (0)
      do j = 1, ma*na
         call trip_add(t, 1, j, 1.0_dp)
      end do
   case (1)
      do c = 1, na
         do r = 1, ma
            call trip_add(t, c, (c - 1)*ma + r, 1.0_dp)
         end do
      end do
   case default
      do c = 1, na
         do r = 1, ma
            call trip_add(t, r, (c - 1)*ma + r, 1.0_dp)
         end do
      end do
   end select
case (k_hstack)
   off = 0
   do j = 1, i - 1
      off = off + pool(arg(j))%rows*pool(arg(j))%cols
   end do
   do j = 1, ma*na
      call trip_add(t, off + j, j, 1.0_dp)
   end do
case (k_vstack)
   off = 0
   do j = 1, i - 1
      off = off + pool(arg(j))%rows
   end do
   do c = 1, na
      do r = 1, ma
         call trip_add(t, (c - 1)*m + off + r, (c - 1)*ma + r, 1.0_dp)
      end do
   end do
case (k_trace)
   do j = 1, ma
      call trip_add(t, 1, (j - 1)*ma + j, 1.0_dp)
   end do
case (k_diag_vec)
   kk = pool(id)%ipar(1)
   do j = 1, ma*na
      if (kk >= 0) then
         call trip_add(t, (j + kk - 1)*m + j, j, 1.0_dp)
      else
         call trip_add(t, (j - 1)*m + j - kk, j, 1.0_dp)
      end if
   end do
case (k_diag_mat)
   kk = pool(id)%ipar(1)
   do j = 1, m
      if (kk >= 0) then
         call trip_add(t, j, (j + kk - 1)*ma + j, 1.0_dp)
      else
         call trip_add(t, j, (j - 1)*ma + j - kk, 1.0_dp)
      end if
   end do
case (k_upper_tri)
   p = 0
   do ii = 1, ma
      do jj = ii + 1, ma
         p = p + 1
         call trip_add(t, p, (jj - 1)*ma + ii, 1.0_dp)
      end do
   end do
case (k_kron)
   call data_triplets(arg(3 - i), ri, ci, vi, cm, cn, cval)
   if (i == 2) then
      ! kron(C, X): out((ii-1)*ma + r, (jj-1)*na + c) = C(ii, jj) X(r, c)
      do j = 1, size(ri)
         do c = 1, na
            do r = 1, ma
               p = (ri(j) - 1)*ma + r
               q = (ci(j) - 1)*na + c
               call trip_add(t, (q - 1)*m + p, (c - 1)*ma + r, vi(j))
            end do
         end do
      end do
   else
      ! kron(X, C): out((r-1)*cm + ii, (c-1)*cn + jj) = X(r, c) C(ii, jj)
      do j = 1, size(ri)
         do c = 1, na
            do r = 1, ma
               p = (r - 1)*cm + ri(j)
               q = (c - 1)*cn + ci(j)
               call trip_add(t, (q - 1)*m + p, (c - 1)*ma + r, vi(j))
            end do
         end do
      end do
   end if
case (k_conv)
   if (present(cval)) then
      d = vecf(cval)
   else
      d = vecf(evaluate(arg(3 - i)))
   end if
   do jj = 1, ma*na
      do ii = 1, size(d)
         if (d(ii) /= 0.0_dp) call trip_add(t, ii + jj - 1, jj, d(ii))
      end do
   end do
case (k_cumsum)
   if (pool(id)%ipar(1) == 1) then
      do c = 1, na
         do r = 1, ma
            do j = 1, r
               call trip_add(t, (c - 1)*ma + r, (c - 1)*ma + j, 1.0_dp)
            end do
         end do
      end do
   else
      do c = 1, na
         do j = 1, c
            do r = 1, ma
               call trip_add(t, (c - 1)*ma + r, (j - 1)*ma + r, 1.0_dp)
            end do
         end do
      end do
   end if
case (k_linmap)
   l = pool(id)%sdata
   return
case default
   call raise_error(cvf_not_implemented, 'no coefficients for node kind '//kind_name(k))
end select
l = trip_csc(t, mo, ma*na)
end function arg_map

! ================================ quadratic objective ====================================

!> coefficients of a scalar quadratic objective: obj = 1/2 x' P x + q' x + d, with P from the
!> SymbolicQuadForm terms (cvxpy's CoeffExtractor.quad_form, P already doubled)
recursive subroutine quad_coeffs(id, vars, p, q, d)
integer, intent(in) :: id
integer, intent(in) :: vars(:)
type(csc_matrix), intent(out) :: p
real(kind=dp), allocatable, intent(out) :: q(:)
real(kind=dp), intent(out) :: d
type(var_map) :: vm
integer, allocatable :: quads(:), r(:), c(:)
real(kind=dp), allocatable :: v(:), row(:, :), cf(:), pd(:, :)
logical, allocatable :: seen(:)
type(csc_matrix) :: a, pq
type(triplets) :: t
integer :: nq, j, k, x, off, ox, s
allocate (seen(npool))
seen = .false.
nq = 0
call collect_leaves(id, k_quad_symbolic, quads, nq, seen)
if (nq == 0) allocate (quads(0))
vm = build_var_map(vars, quads(1:nq))
a = affine_coeffs(id, vm)
if (a%m /= 1) call raise_error(cvf_value_error, 'objective must be scalar')
row = csc_to_dense(a)
q = row(1, 1:vm%nx)
d = row(1, vm%ncol + 1)
do j = 1, nq
   off = vm%off(quads(j))
   s = pool(quads(j))%rows*pool(quads(j))%cols
   cf = row(1, off + 1:off + s)
   x = pool(quads(j))%args(1)
   if (pool(x)%kind /= k_variable .or. has_dim_reducing_attr(x)) &
      call raise_error(cvf_type_error, 'quadratic term of a non-variable')
   ox = vm%off(x)
   if (ox < 0) call raise_error(cvf_value_error, 'variable of a quadratic term not in x')
   pq = pool(quads(j))%sdata
   call csc_get_triplets(pq, r, c, v)
   if (pool(quads(j))%ipar(1) == 0) then
      do k = 1, size(r)
         call trip_add(t, ox + r(k), ox + c(k), 2.0_dp*cf(1)*v(k))
      end do
   else
      do k = 1, size(r)
         if (r(k) == c(k)) call trip_add(t, ox + r(k), ox + c(k), 2.0_dp*cf(r(k))*v(k))
      end do
   end if
end do
p = trip_csc(t, vm%nx, vm%nx)
if (allocated(pd)) deallocate (pd)
end subroutine quad_coeffs

!> coefficients of a scalar quadratic objective with symbolic parameters params (theta):
!> obj = 1/2 x' P(theta) x + q(theta)' x + d(theta).  Each list holds (row, col, slice, value)
!> with slice 0 the constant part: pt the entries of P, qt those of q (row 1, col = index)
!> and dt the offset (row 1, col 1).
recursive subroutine quad_coeffs_param(id, vars, params, pt, qt, dt)
integer, intent(in) :: id
integer, intent(in) :: vars(:), params(:)
type(slice_triplets), intent(out) :: pt, qt, dt
type(var_map) :: vm
integer, allocatable :: quads(:), r(:), c(:), owner(:), pr(:), pc(:)
real(kind=dp), allocatable :: v(:), pv(:)
logical, allocatable :: seen(:)
type(csc_matrix) :: a
integer :: nq, j, k, x, ox, ncp, s, col, li, oq, sz
allocate (seen(npool))
seen = .false.
nq = 0
call collect_leaves(id, k_quad_symbolic, quads, nq, seen)
if (nq == 0) allocate (quads(0))
vm = build_var_map(vars, quads(1:nq), params)
a = affine_coeffs(id, vm)
if (a%m /= 1) call raise_error(cvf_value_error, 'objective must be scalar')
ncp = vm%ncol + 1
allocate (owner(vm%ncol))
owner = 0
do j = 1, nq
   oq = vm%off(quads(j))
   sz = pool(quads(j))%rows*pool(quads(j))%cols
   owner(oq + 1:oq + sz) = j
   x = pool(quads(j))%args(1)
   if (pool(x)%kind /= k_variable .or. has_dim_reducing_attr(x)) &
      call raise_error(cvf_type_error, 'quadratic term of a non-variable')
   if (vm%off(x) < 0) call raise_error(cvf_value_error, &
      'variable of a quadratic term not in x')
end do
call csc_get_triplets(a, r, c, v)
do k = 1, size(r)
   s = (c(k) - 1)/ncp
   col = mod(c(k) - 1, ncp) + 1
   if (col <= vm%nx) then
      call strip_add(qt, 1, col, s, v(k))
   else if (col == ncp) then
      call strip_add(dt, 1, 1, s, v(k))
   else
      j = owner(col)
      li = col - vm%off(quads(j))
      ox = vm%off(pool(quads(j))%args(1))
      call csc_get_triplets(pool(quads(j))%sdata, pr, pc, pv)
      if (pool(quads(j))%ipar(1) == 0) then
         do x = 1, size(pr)
            call strip_add(pt, ox + pr(x), ox + pc(x), s, 2.0_dp*v(k)*pv(x))
         end do
      else
         do x = 1, size(pr)
            if (pr(x) == li .and. pc(x) == li) &
               call strip_add(pt, ox + li, ox + li, s, 2.0_dp*v(k)*pv(x))
         end do
      end if
   end if
end do
end subroutine quad_coeffs_param

end module cvf_linop
