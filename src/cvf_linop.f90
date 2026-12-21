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
module cvf_linop
use cvf_kinds, only: dp, raise_error, cvf_value_error, cvf_type_error, cvf_not_implemented
use cvf_sparse, only: csc_matrix, csc_from_triplets, csc_nnz, csc_to_dense, csc_from_dense
use cvf_expression
implicit none
private

public :: var_map, build_var_map, affine_coeffs, quad_coeffs, csc_matmul, csc_add, &
   csc_scale, csc_select_cols, csc_get_triplets, upper_tri_to_full, csc_kron_eye

!> offsets of the variables (and, for quadratic objectives, of the quadratic terms) in x
type :: var_map
   integer :: nx = 0                   !< length of x
   integer :: ncol = 0                 !< columns besides the constant: nx (+ quad dummies)
   integer, allocatable :: off(:)      !< off(node id): 0-based offset, -1 if not in x
   integer, allocatable :: vars(:)     !< variable node ids in order
end type var_map

!> growable triplet list
type :: triplets
   integer :: n = 0
   integer, allocatable :: r(:), c(:)
   real(kind=dp), allocatable :: v(:)
end type triplets

contains

! ================================ sparse helpers =========================================

subroutine trip_add(t, i, j, v)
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

function trip_csc(t, m, n) result(a)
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
subroutine csc_get_triplets(a, r, c, v)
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

!> sparse product a*b
function csc_matmul(a, b) result(c)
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

subroutine grow(ri, rv, cap, nz)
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
function csc_add(a, b, alpha, beta) result(c)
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

function csc_scale(a, s) result(c)
type(csc_matrix), intent(in) :: a
real(kind=dp), intent(in) :: s
type(csc_matrix) :: c
c = a
c%nzval = s*c%nzval
end function csc_scale

!> columns j1..j2 of a
function csc_select_cols(a, j1, j2) result(c)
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
function csc_kron_eye(a, n, left) result(c)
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
function upper_tri_to_full(n) result(a)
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
subroutine const_triplets(id, r, c, v, m, n)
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

! ================================ variable map ===========================================

!> offsets of the variables in vars (in order, each of size leaf_size) and, if quad present,
!> of the quadratic terms quad (after the variables)
function build_var_map(vars, quad) result(vm)
integer, intent(in) :: vars(:)
integer, intent(in), optional :: quad(:)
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
end function build_var_map

! ================================ affine coefficients ====================================

!> the (size(e) x (ncol + 1)) matrix [A b] with vec(e) = A x + b
recursive function affine_coeffs(id, vm) result(a)
integer, intent(in) :: id
type(var_map), intent(in) :: vm
type(csc_matrix) :: a
type(csc_matrix) :: l, ai
type(triplets) :: t
integer :: k, i, m, ncol, na, off, sz
integer, allocatable :: arg(:)
real(kind=dp), allocatable :: d(:)
logical :: first
k = pool(id)%kind
m = pool(id)%rows*pool(id)%cols
ncol = vm%ncol + 1
select case (k)
case (k_variable)
   if (id > size(vm%off)) call raise_error(cvf_value_error, 'variable not in the problem')
   off = vm%off(id)
   if (off < 0) call raise_error(cvf_value_error, 'variable not in the problem')
   if (has_dim_reducing_attr(id)) then
      l = upper_tri_to_full(pool(id)%rows)
      call shift_cols(l, off, ncol, a)
   else
      do i = 1, m
         call trip_add(t, i, off + i, 1.0_dp)
      end do
      a = trip_csc(t, m, ncol)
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
   a = trip_csc(t, m, ncol)
   return
end select
if (k <= k_constant .or. is_constant_id(id)) then
   d = vecf(evaluate(id))
   do i = 1, m
      call trip_add(t, i, ncol, d(i))
   end do
   a = trip_csc(t, m, ncol)
   return
end if
if (k >= k_first_atom) call raise_error(cvf_type_error, 'atom '//kind_name(k)// &
   ' must be canonicalized before coefficient extraction')
arg = pool(id)%args
na = size(arg)
first = .true.
do i = 1, na
   if (na == 2 .and. (k == k_multiply .or. k == k_matmul .or. k == k_kron .or. &
      k == k_conv .or. k == k_div)) then
      ! the constant operand enters through L
      if (is_constant_id(arg(i))) cycle
      if (.not. is_constant_id(arg(3 - i))) call raise_error(cvf_type_error, &
         'product of two non-constant expressions is not affine')
      if (k == k_div .and. i == 2) call raise_error(cvf_type_error, &
         'division by a non-constant expression is not affine')
   end if
   l = arg_map(id, i)
   ai = csc_matmul(l, affine_coeffs(arg(i), vm))
   if (first) then
      a = ai
      first = .false.
   else
      a = csc_add(a, ai)
   end if
end do
if (first) then
   sz = 0
   a = trip_csc(t, m, ncol)
end if
end function affine_coeffs

!> place the columns of l at offset off in an (l%m x ncol) matrix
subroutine shift_cols(l, off, ncol, a)
type(csc_matrix), intent(in) :: l
integer, intent(in) :: off, ncol
type(csc_matrix), intent(out) :: a
integer, allocatable :: r(:), c(:)
real(kind=dp), allocatable :: v(:)
call csc_get_triplets(l, r, c, v)
a = csc_from_triplets(l%m, ncol, r, c + off, v)
end subroutine shift_cols

!> L_i: vec(node) = sum_i L_i vec(arg_i) for the affine node id
function arg_map(id, i) result(l)
integer, intent(in) :: id, i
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
   cv = evaluate(arg(3 - i))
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
   call const_triplets(arg(3 - i), ri, ci, vi, cm, cn)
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
   call const_triplets(arg(3 - i), ri, ci, vi, cm, cn)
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
   d = vecf(evaluate(arg(3 - i)))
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
subroutine quad_coeffs(id, vars, p, q, d)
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

end module cvf_linop
