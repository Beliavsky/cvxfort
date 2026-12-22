!> Affine atoms and the arithmetic operators of expressions.  Translated from cvxpy
!> atoms/affine/*.py (add_expr, unary_operators, binary_operators, index, transpose, reshape,
!> sum, hstack, vstack, bmat, trace, diag, upper_tri, vec, kron, conv, cumsum, promote) and the
!> operator methods of expressions/expression.py.
!>
!> Operators: + - (unary and binary), * (elementwise, numpy's multiply), / (by a constant),
!> .mm. and matmul (matrix product).  Operands may be expressions or real scalars, vectors
!> (columns; a vector on the left of a matrix product is a row, as in numpy) and matrices;
!> scalars are broadcast.  Note that .mm., being a user-defined binary operator, has the lowest
!> precedence: write (a .mm. x) + b, or matmul(a, x) + b.
!>
!> Shapes follow the Fortran conventions: vectors are n x 1 columns, transpose of a column is a
!> row, hstack of columns builds a matrix (use vstack to concatenate vectors), slice and index
!> with two ranges return blocks.  Indices are 1-based.
module cvf_atoms_affine
use cvf_kinds, only: dp, raise_error, cvf_value_error
use cvf_sparse, only: csc_matrix
use cvf_expression
implicit none
private

public :: operator(+), operator(-), operator(*), operator(/), operator(.mm.), matmul, &
   add, neg, multiply, divide, mm, index, slice, transpose, reshape, sum, vec, hstack, vstack, &
   bmat, trace, diag, upper_tri, kron, conv, convolve, cumsum, promote, linear_map, &
   select_entries, as_expr

interface operator(+)
   module procedure add_ee, add_er0, add_r0e, add_er1, add_r1e, add_er2, add_r2e, &
      add_ei0, add_i0e, uplus
end interface
interface operator(-)
   module procedure sub_ee, sub_er0, sub_r0e, sub_er1, sub_r1e, sub_er2, sub_r2e, &
      sub_ei0, sub_i0e, neg
end interface
interface operator(*)
   module procedure mul_ee, mul_er0, mul_r0e, mul_er1, mul_r1e, mul_er2, mul_r2e, &
      mul_ei0, mul_i0e
end interface
interface operator(/)
   module procedure div_ee, div_er0, div_er1, div_er2, div_ei0
end interface
interface operator(.mm.)
   module procedure mm, mm_r2e, mm_er2, mm_r1e, mm_er1, mm_spe, mm_esp
end interface
interface matmul
   module procedure mm, mm_r2e, mm_er2, mm_r1e, mm_er1, mm_spe, mm_esp
end interface
interface index
   module procedure index_1, index_2, index_v, index_vv
end interface
interface transpose
   module procedure transpose_e
end interface
interface reshape
   module procedure reshape_e
end interface
interface sum
   module procedure sum_e
end interface
interface kron
   module procedure kron_ee, kron_r2e, kron_er2
end interface
interface conv
   module procedure conv_ee, conv_r1e, conv_er1
end interface
interface convolve
   module procedure conv_ee, conv_r1e, conv_er1
end interface
interface as_expr
   module procedure as_expr_r0, as_expr_r1, as_expr_r2
end interface

contains

recursive type(expr) function as_expr_r0(x) result(e)
real(kind=dp), intent(in) :: x
e = constant(x)
end function as_expr_r0

recursive type(expr) function as_expr_r1(x) result(e)
real(kind=dp), intent(in) :: x(:)
e = constant(x)
end function as_expr_r1

recursive type(expr) function as_expr_r2(x) result(e)
real(kind=dp), intent(in) :: x(:, :)
e = constant(x)
end function as_expr_r2

! ================================ addition ===============================================

!> broadcast shape of two operands (equal shapes, or one of them scalar)
recursive subroutine broadcast_shape(a, b, m, n, op)
type(expr), intent(in) :: a, b
integer, intent(out) :: m, n
character(len=*), intent(in) :: op
if (nrows(a) == nrows(b) .and. ncols(a) == ncols(b)) then
   m = nrows(a)
   n = ncols(a)
else if (nsize(a) == 1) then
   m = nrows(b)
   n = ncols(b)
else if (nsize(b) == 1) then
   m = nrows(a)
   n = ncols(a)
else
   m = 0
   n = 0
   call raise_error(cvf_value_error, 'Cannot broadcast dimensions in '//op//': ('// &
      dims(a)//') and ('//dims(b)//')')
end if
end subroutine broadcast_shape

recursive function dims(a) result(s)
type(expr), intent(in) :: a
character(len=:), allocatable :: s
character(len=32) :: buf
write (buf, '(i0,", ",i0)') nrows(a), ncols(a)
s = trim(buf)
end function dims

!> AddExpression: nested sums are flattened as in cvxpy
recursive type(expr) function add(a, b) result(e)
type(expr), intent(in) :: a, b
integer :: m, n
integer, allocatable :: args(:)
call broadcast_shape(a, b, m, n, 'addition')
args = [terms(a), terms(b)]
e%id = new_node(k_add, m, n, args=args)
end function add

recursive function terms(a) result(t)
type(expr), intent(in) :: a
integer, allocatable :: t(:)
if (pool(a%id)%kind == k_add) then
   t = pool(a%id)%args
else
   t = [a%id]
end if
end function terms

recursive type(expr) function uplus(a) result(e)
type(expr), intent(in) :: a
e = a
end function uplus

recursive type(expr) function neg(a) result(e)
type(expr), intent(in) :: a
e%id = new_node(k_neg, nrows(a), ncols(a), args=[a%id])
end function neg

recursive type(expr) function add_ee(a, b) result(e)
type(expr), intent(in) :: a, b
e = add(a, b)
end function add_ee

recursive type(expr) function add_er0(a, b) result(e)
type(expr), intent(in) :: a
real(kind=dp), intent(in) :: b
e = add(a, constant(b))
end function add_er0

recursive type(expr) function add_r0e(a, b) result(e)
real(kind=dp), intent(in) :: a
type(expr), intent(in) :: b
e = add(constant(a), b)
end function add_r0e

recursive type(expr) function add_er1(a, b) result(e)
type(expr), intent(in) :: a
real(kind=dp), intent(in) :: b(:)
e = add(a, constant(b))
end function add_er1

recursive type(expr) function add_r1e(a, b) result(e)
real(kind=dp), intent(in) :: a(:)
type(expr), intent(in) :: b
e = add(constant(a), b)
end function add_r1e

recursive type(expr) function add_er2(a, b) result(e)
type(expr), intent(in) :: a
real(kind=dp), intent(in) :: b(:, :)
e = add(a, constant(b))
end function add_er2

recursive type(expr) function add_r2e(a, b) result(e)
real(kind=dp), intent(in) :: a(:, :)
type(expr), intent(in) :: b
e = add(constant(a), b)
end function add_r2e

recursive type(expr) function add_ei0(a, b) result(e)
type(expr), intent(in) :: a
integer, intent(in) :: b
e = add(a, constant(real(b, dp)))
end function add_ei0

recursive type(expr) function add_i0e(a, b) result(e)
integer, intent(in) :: a
type(expr), intent(in) :: b
e = add(constant(real(a, dp)), b)
end function add_i0e

! a - b = a + (-b), as cvxpy's __sub__
recursive type(expr) function sub_ee(a, b) result(e)
type(expr), intent(in) :: a, b
e = add(a, neg(b))
end function sub_ee

recursive type(expr) function sub_er0(a, b) result(e)
type(expr), intent(in) :: a
real(kind=dp), intent(in) :: b
e = add(a, neg(constant(b)))
end function sub_er0

recursive type(expr) function sub_r0e(a, b) result(e)
real(kind=dp), intent(in) :: a
type(expr), intent(in) :: b
e = add(constant(a), neg(b))
end function sub_r0e

recursive type(expr) function sub_er1(a, b) result(e)
type(expr), intent(in) :: a
real(kind=dp), intent(in) :: b(:)
e = add(a, neg(constant(b)))
end function sub_er1

recursive type(expr) function sub_r1e(a, b) result(e)
real(kind=dp), intent(in) :: a(:)
type(expr), intent(in) :: b
e = add(constant(a), neg(b))
end function sub_r1e

recursive type(expr) function sub_er2(a, b) result(e)
type(expr), intent(in) :: a
real(kind=dp), intent(in) :: b(:, :)
e = add(a, neg(constant(b)))
end function sub_er2

recursive type(expr) function sub_r2e(a, b) result(e)
real(kind=dp), intent(in) :: a(:, :)
type(expr), intent(in) :: b
e = add(constant(a), neg(b))
end function sub_r2e

recursive type(expr) function sub_ei0(a, b) result(e)
type(expr), intent(in) :: a
integer, intent(in) :: b
e = add(a, neg(constant(real(b, dp))))
end function sub_ei0

recursive type(expr) function sub_i0e(a, b) result(e)
integer, intent(in) :: a
type(expr), intent(in) :: b
e = add(constant(real(a, dp)), neg(b))
end function sub_i0e

! ================================ products ===============================================

!> elementwise product (cvxpy's multiply); scalars are broadcast
recursive type(expr) function multiply(a, b) result(e)
type(expr), intent(in) :: a, b
integer :: m, n
call broadcast_shape(a, b, m, n, 'multiply')
e%id = new_node(k_multiply, m, n, args=[a%id, b%id])
end function multiply

recursive type(expr) function mul_ee(a, b) result(e)
type(expr), intent(in) :: a, b
e = multiply(a, b)
end function mul_ee

recursive type(expr) function mul_er0(a, b) result(e)
type(expr), intent(in) :: a
real(kind=dp), intent(in) :: b
e = multiply(a, constant(b))
end function mul_er0

recursive type(expr) function mul_r0e(a, b) result(e)
real(kind=dp), intent(in) :: a
type(expr), intent(in) :: b
e = multiply(constant(a), b)
end function mul_r0e

recursive type(expr) function mul_er1(a, b) result(e)
type(expr), intent(in) :: a
real(kind=dp), intent(in) :: b(:)
e = multiply(a, constant(b))
end function mul_er1

recursive type(expr) function mul_r1e(a, b) result(e)
real(kind=dp), intent(in) :: a(:)
type(expr), intent(in) :: b
e = multiply(constant(a), b)
end function mul_r1e

recursive type(expr) function mul_er2(a, b) result(e)
type(expr), intent(in) :: a
real(kind=dp), intent(in) :: b(:, :)
e = multiply(a, constant(b))
end function mul_er2

recursive type(expr) function mul_r2e(a, b) result(e)
real(kind=dp), intent(in) :: a(:, :)
type(expr), intent(in) :: b
e = multiply(constant(a), b)
end function mul_r2e

recursive type(expr) function mul_ei0(a, b) result(e)
type(expr), intent(in) :: a
integer, intent(in) :: b
e = multiply(a, constant(real(b, dp)))
end function mul_ei0

recursive type(expr) function mul_i0e(a, b) result(e)
integer, intent(in) :: a
type(expr), intent(in) :: b
e = multiply(constant(real(a, dp)), b)
end function mul_i0e

!> elementwise division (cvxpy's DivExpression); the divisor should be constant
recursive type(expr) function divide(a, b) result(e)
type(expr), intent(in) :: a, b
integer :: m, n
call broadcast_shape(a, b, m, n, 'division')
e%id = new_node(k_div, m, n, args=[a%id, b%id])
end function divide

recursive type(expr) function div_ee(a, b) result(e)
type(expr), intent(in) :: a, b
e = divide(a, b)
end function div_ee

recursive type(expr) function div_er0(a, b) result(e)
type(expr), intent(in) :: a
real(kind=dp), intent(in) :: b
e = divide(a, constant(b))
end function div_er0

recursive type(expr) function div_er1(a, b) result(e)
type(expr), intent(in) :: a
real(kind=dp), intent(in) :: b(:)
e = divide(a, constant(b))
end function div_er1

recursive type(expr) function div_er2(a, b) result(e)
type(expr), intent(in) :: a
real(kind=dp), intent(in) :: b(:, :)
e = divide(a, constant(b))
end function div_er2

recursive type(expr) function div_ei0(a, b) result(e)
type(expr), intent(in) :: a
integer, intent(in) :: b
e = divide(a, constant(real(b, dp)))
end function div_ei0

!> matrix product (cvxpy's MulExpression, the @ operator).  Two column vectors of the same
!> length give their inner product (numpy's 1-d semantics); a scalar operand scales.
recursive function mm(a, b) result(e)
type(expr), intent(in) :: a, b
type(expr) :: e
if (ncols(a) == nrows(b)) then
   e%id = new_node(k_matmul, nrows(a), ncols(b), args=[a%id, b%id])
else if (ncols(a) == 1 .and. ncols(b) == 1 .and. nrows(a) == nrows(b)) then
   e = mm(transpose_e(a), b)
else if (nsize(a) == 1 .or. nsize(b) == 1) then
   e = multiply(a, b)
else
   call raise_error(cvf_value_error, 'matmul: incompatible dimensions ('//dims(a)// &
      ') and ('//dims(b)//')')
end if
end function mm

recursive type(expr) function mm_r2e(a, b) result(e)
real(kind=dp), intent(in) :: a(:, :)
type(expr), intent(in) :: b
e = mm(constant(a), b)
end function mm_r2e

recursive type(expr) function mm_er2(a, b) result(e)
type(expr), intent(in) :: a
real(kind=dp), intent(in) :: b(:, :)
e = mm(a, constant(b))
end function mm_er2

!> a vector on the left is a row vector
recursive type(expr) function mm_r1e(a, b) result(e)
real(kind=dp), intent(in) :: a(:)
type(expr), intent(in) :: b
e = mm(constant(reshape(a, [1, size(a)])), b)
end function mm_r1e

recursive type(expr) function mm_er1(a, b) result(e)
type(expr), intent(in) :: a
real(kind=dp), intent(in) :: b(:)
e = mm(a, constant(b))
end function mm_er1

recursive type(expr) function mm_spe(a, b) result(e)
type(csc_matrix), intent(in) :: a
type(expr), intent(in) :: b
e = mm(constant(a), b)
end function mm_spe

recursive type(expr) function mm_esp(a, b) result(e)
type(expr), intent(in) :: a
type(csc_matrix), intent(in) :: b
e = mm(a, constant(b))
end function mm_esp

! ================================ indexing ===============================================

!> select entries by column-major linear indices into an (m x n) result
recursive type(expr) function select_entries(a, lin, m, n) result(e)
type(expr), intent(in) :: a
integer, intent(in) :: lin(:), m, n
if (size(lin) /= m*n) call raise_error(cvf_value_error, 'select_entries: size mismatch')
if (size(lin) > 0) then
   if (minval(lin) < 1 .or. maxval(lin) > nsize(a)) &
      call raise_error(cvf_value_error, 'index out of bounds')
end if
e%id = new_node(k_index, m, n, args=[a%id], ipar=lin)
end function select_entries

!> element i of a vector (or the i-th entry in column-major order)
recursive type(expr) function index_1(a, i) result(e)
type(expr), intent(in) :: a
integer, intent(in) :: i
e = select_entries(a, [i], 1, 1)
end function index_1

!> entry (i, j)
recursive type(expr) function index_2(a, i, j) result(e)
type(expr), intent(in) :: a
integer, intent(in) :: i, j
if (i < 1 .or. i > nrows(a) .or. j < 1 .or. j > ncols(a)) &
   call raise_error(cvf_value_error, 'index out of bounds')
e = select_entries(a, [i + (j - 1)*nrows(a)], 1, 1)
end function index_2

!> entries idx of a vector (column-major linear indices), as a column vector
recursive type(expr) function index_v(a, idx) result(e)
type(expr), intent(in) :: a
integer, intent(in) :: idx(:)
e = select_entries(a, idx, size(idx), 1)
end function index_v

!> the submatrix a(rows, cols), as Fortran's vector subscripts
recursive type(expr) function index_vv(a, rows, cols) result(e)
type(expr), intent(in) :: a
integer, intent(in) :: rows(:), cols(:)
integer, allocatable :: lin(:)
integer :: i, j, k
allocate (lin(size(rows)*size(cols)))
k = 0
do j = 1, size(cols)
   do i = 1, size(rows)
      k = k + 1
      if (rows(i) < 1 .or. rows(i) > nrows(a) .or. cols(j) < 1 .or. cols(j) > ncols(a)) &
         call raise_error(cvf_value_error, 'index out of bounds')
      lin(k) = rows(i) + (cols(j) - 1)*nrows(a)
   end do
end do
e = select_entries(a, lin, size(rows), size(cols))
end function index_vv

!> the block a(r1:r2:rstep, c1:c2:cstep) (all columns by default); for a vector, the
!> elements r1:r2:rstep (a row vector keeps its orientation)
recursive type(expr) function slice(a, r1, r2, c1, c2, rstep, cstep) result(e)
type(expr), intent(in) :: a
integer, intent(in) :: r1, r2
integer, intent(in), optional :: c1, c2, rstep, cstep
integer :: i1, i2, j1, j2, si, sj, i
integer, allocatable :: rr(:), cc(:)
si = 1
sj = 1
if (present(rstep)) si = rstep
if (present(cstep)) sj = cstep
i1 = r1
i2 = r2
j1 = 1
j2 = ncols(a)
if (present(c1)) j1 = c1
if (present(c2)) j2 = c2
if (nrows(a) == 1 .and. ncols(a) > 1 .and. .not. present(c1)) then
   ! a row vector: the range applies to its entries
   e = index_vv(a, [1], [(i, i=i1, i2, si)])
   return
end if
rr = [(i, i=i1, i2, si)]
cc = [(i, i=j1, j2, sj)]
e = index_vv(a, rr, cc)
end function slice

! ================================ shape atoms ============================================

recursive type(expr) function transpose_e(a) result(e)
type(expr), intent(in) :: a
e%id = new_node(k_transpose, ncols(a), nrows(a), args=[a%id])
end function transpose_e

!> reshape in column-major order (cvxpy's reshape with order='F')
recursive type(expr) function reshape_e(a, shape) result(e)
type(expr), intent(in) :: a
integer, intent(in) :: shape(2)
if (shape(1)*shape(2) /= nsize(a)) &
   call raise_error(cvf_value_error, 'reshape: cannot reshape ('//dims(a)//')')
e%id = new_node(k_reshape, shape(1), shape(2), args=[a%id])
end function reshape_e

!> vec: the entries in column-major order as a column
recursive type(expr) function vec(a) result(e)
type(expr), intent(in) :: a
e = reshape_e(a, [nsize(a), 1])
end function vec

!> sum of all entries, or along dim (1: column sums, cvxpy's axis=0; 2: row sums, axis=1).
!> The result of a reduction along a dimension is a column vector, or keeps the reduced
!> dimension as 1 if keepdims.
recursive type(expr) function sum_e(a, dim, keepdims) result(e)
type(expr), intent(in) :: a
integer, intent(in), optional :: dim
logical, intent(in), optional :: keepdims
integer :: d
logical :: keep
d = 0
keep = .false.
if (present(dim)) d = dim
if (present(keepdims)) keep = keepdims
select case (d)
case (0)
   e%id = new_node(k_sum, 1, 1, args=[a%id], ipar=[0])
case (1)
   if (keep) then
      e%id = new_node(k_sum, 1, ncols(a), args=[a%id], ipar=[1])
   else
      e%id = new_node(k_sum, ncols(a), 1, args=[a%id], ipar=[1])
   end if
case (2)
   e%id = new_node(k_sum, nrows(a), 1, args=[a%id], ipar=[2])
case default
   call raise_error(cvf_value_error, 'sum: dim must be 1 or 2')
end select
end function sum_e

!> horizontal concatenation (equal numbers of rows)
recursive type(expr) function hstack(list) result(e)
type(expr), intent(in) :: list(:)
integer :: i, n
if (size(list) == 0) call raise_error(cvf_value_error, 'hstack: empty list')
n = 0
do i = 1, size(list)
   if (nrows(list(i)) /= nrows(list(1))) &
      call raise_error(cvf_value_error, 'hstack: all arguments must have the same rows')
   n = n + ncols(list(i))
end do
e%id = new_node(k_hstack, nrows(list(1)), n, args=list%id)
end function hstack

!> vertical concatenation (equal numbers of columns)
recursive type(expr) function vstack(list) result(e)
type(expr), intent(in) :: list(:)
integer :: i, m
if (size(list) == 0) call raise_error(cvf_value_error, 'vstack: empty list')
m = 0
do i = 1, size(list)
   if (ncols(list(i)) /= ncols(list(1))) &
      call raise_error(cvf_value_error, 'vstack: all arguments must have the same columns')
   m = m + nrows(list(i))
end do
e%id = new_node(k_vstack, m, ncols(list(1)), args=list%id)
end function vstack

!> block matrix: blocks(i, j) is the block in block row i, block column j (cvxpy's bmat,
!> vstack of hstacks)
recursive type(expr) function bmat(blocks) result(e)
type(expr), intent(in) :: blocks(:, :)
type(expr), allocatable :: rows(:)
integer :: i
allocate (rows(size(blocks, 1)))
do i = 1, size(blocks, 1)
   rows(i) = hstack(blocks(i, :))
end do
e = vstack(rows)
end function bmat

recursive type(expr) function trace(a) result(e)
type(expr), intent(in) :: a
if (nrows(a) /= ncols(a)) call raise_error(cvf_value_error, 'trace: argument must be square')
e%id = new_node(k_trace, 1, 1, args=[a%id])
end function trace

!> diag of a vector: the matrix with the vector on its k-th diagonal; diag of a square
!> matrix: its k-th diagonal as a column
recursive type(expr) function diag(a, k) result(e)
type(expr), intent(in) :: a
integer, intent(in), optional :: k
integer :: kk, n
kk = 0
if (present(k)) kk = k
if (nrows(a) == 1 .or. ncols(a) == 1) then
   n = nsize(a) + abs(kk)
   e%id = new_node(k_diag_vec, n, n, args=[a%id], ipar=[kk])
else
   if (nrows(a) /= ncols(a)) call raise_error(cvf_value_error, 'diag: matrix must be square')
   n = nrows(a) - abs(kk)
   if (n < 1) call raise_error(cvf_value_error, 'diag: offset too large')
   e%id = new_node(k_diag_mat, n, 1, args=[a%id], ipar=[kk])
end if
end function diag

!> strictly upper triangular entries of a square matrix, row by row
recursive type(expr) function upper_tri(a) result(e)
type(expr), intent(in) :: a
integer :: n
if (nrows(a) /= ncols(a)) call raise_error(cvf_value_error, 'upper_tri: must be square')
n = nrows(a)
e%id = new_node(k_upper_tri, n*(n - 1)/2, 1, args=[a%id])
end function upper_tri

!> Kronecker product; one of the operands must be constant for the result to be affine
recursive type(expr) function kron_ee(a, b) result(e)
type(expr), intent(in) :: a, b
e%id = new_node(k_kron, nrows(a)*nrows(b), ncols(a)*ncols(b), args=[a%id, b%id])
end function kron_ee

recursive type(expr) function kron_r2e(a, b) result(e)
real(kind=dp), intent(in) :: a(:, :)
type(expr), intent(in) :: b
e = kron_ee(constant(a), b)
end function kron_r2e

recursive type(expr) function kron_er2(a, b) result(e)
type(expr), intent(in) :: a
real(kind=dp), intent(in) :: b(:, :)
e = kron_ee(a, constant(b))
end function kron_er2

!> full 1-d convolution of two vectors (one constant), length m + n - 1
recursive type(expr) function conv_ee(a, b) result(e)
type(expr), intent(in) :: a, b
if (.not. ((nrows(a) == 1 .or. ncols(a) == 1) .and. (nrows(b) == 1 .or. ncols(b) == 1))) &
   call raise_error(cvf_value_error, 'conv: arguments must be vectors')
e%id = new_node(k_conv, nsize(a) + nsize(b) - 1, 1, args=[a%id, b%id])
end function conv_ee

recursive type(expr) function conv_r1e(a, b) result(e)
real(kind=dp), intent(in) :: a(:)
type(expr), intent(in) :: b
e = conv_ee(constant(a), b)
end function conv_r1e

recursive type(expr) function conv_er1(a, b) result(e)
type(expr), intent(in) :: a
real(kind=dp), intent(in) :: b(:)
e = conv_ee(a, constant(b))
end function conv_er1

!> cumulative sum along dim (1, the default: down each column, cvxpy's axis=0; 2: rows)
recursive type(expr) function cumsum(a, dim) result(e)
type(expr), intent(in) :: a
integer, intent(in), optional :: dim
integer :: d
d = 1
if (present(dim)) d = dim
if (d /= 1 .and. d /= 2) call raise_error(cvf_value_error, 'cumsum: dim must be 1 or 2')
e%id = new_node(k_cumsum, nrows(a), ncols(a), args=[a%id], ipar=[d])
end function cumsum

!> a scalar broadcast to a (rows x cols) array
recursive type(expr) function promote(a, rows, cols) result(e)
type(expr), intent(in) :: a
integer, intent(in) :: rows, cols
if (nsize(a) /= 1) call raise_error(cvf_value_error, 'promote: argument must be scalar')
e%id = new_node(k_promote, rows, cols, args=[a%id])
end function promote

!> the linear map vec(out) = m * vec(a), out of shape (rows x cols): any affine atom can be
!> expressed with it
recursive type(expr) function linear_map(a, m, rows, cols) result(e)
type(expr), intent(in) :: a
type(csc_matrix), intent(in) :: m
integer, intent(in) :: rows, cols
if (m%n /= nsize(a) .or. m%m /= rows*cols) &
   call raise_error(cvf_value_error, 'linear_map: dimensions do not match')
e%id = new_node(k_linmap, rows, cols, args=[a%id], sdata=m)
end function linear_map

end module cvf_atoms_affine
