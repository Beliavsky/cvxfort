!> Piecewise-linear atoms: abs, maximum, minimum, pos, neg_part, max, min, sum_largest,
!> sum_smallest, cummax, dotsort, ptp, cvar and scalene, with their DCP rules, numeric values
!> and canonicalizers.  Translated from cvxpy atoms/elementwise/{abs,maximum,minimum,pos,neg,
!> scalene}.py, atoms/{max,min,sum_largest,sum_smallest,cummax,dotsort,ptp,cvar}.py,
!> atoms/axis_atom.py and reductions/eliminate_pwl/canonicalizers/{abs,maximum,minimum,max,
!> min,sum_largest,cummax,dotsort}_canon.py (cvxpy 1.9.4).
!>
!> Reductions along a dimension follow the convention of sum (cvf_atoms_affine): dim = 1
!> (cvxpy's axis=0) reduces each column, dim = 2 (axis=1) each row, and the result is a column
!> vector (with keepdims and dim = 1, a row 1 x ncols).  A vector (n x 1 or 1 x n) is
!> cvxpy's 1-d array: no dim (or dim = 1 for a column) reduces all of it.
!>
!> Names: cvxpy's neg(x) = -minimum(x, 0) is neg_part here (neg is the unary minus of
!> cvf_atoms_affine); abs, max and min extend the Fortran intrinsics.
module cvf_atoms_pwl
use cvf_kinds, only: dp, raise_error, cvf_value_error
use cvf_sparse, only: csc_matrix
use cvf_expression
use cvf_atoms_affine
use cvf_constraint
use cvf_canon, only: register_canon
implicit none
private

public :: abs, maximum, minimum, pos, neg_part, max, min, sum_largest, sum_smallest, cummax, &
   dotsort, ptp, cvar, scalene
! helpers for other atom modules
public :: abs_canon_expr, reduce_shape, reduce_dim, promote_reduced, reduce_values

integer, save :: k_abs = 0, k_maximum = 0, k_minimum = 0, k_max = 0, k_min = 0, &
   k_sum_largest = 0, k_cummax = 0, k_dotsort = 0, k_nonneg_wrap = 0

interface abs
   module procedure abs_e
end interface
interface max
   module procedure max_e
end interface
interface min
   module procedure min_e
end interface
interface maximum
   module procedure maximum_ee, maximum_er0, maximum_r0e, maximum_list
end interface
interface minimum
   module procedure minimum_ee, minimum_er0, minimum_r0e, minimum_list
end interface
interface dotsort
   module procedure dotsort_ee, dotsort_er
end interface

contains

recursive subroutine init_atoms()
if (k_abs > 0) return
k_abs = reg('abs', always, never, abs_incr, abs_decr, nonneg_sign, abs_numeric)
call register_canon(k_abs, cone=abs_canon)
k_maximum = reg('maximum', always, never, yes, no, maximum_sign, maximum_numeric)
call register_canon(k_maximum, cone=maximum_canon)
k_minimum = reg('minimum', never, always, yes, no, minimum_sign, minimum_numeric)
call register_canon(k_minimum, cone=minimum_canon)
k_max = reg('max', always, never, yes, no, arg_sign, max_numeric)
call register_canon(k_max, cone=max_canon)
k_min = reg('min', never, always, yes, no, arg_sign, min_numeric)
call register_canon(k_min, cone=min_canon)
k_sum_largest = reg('sum_largest', always, never, yes, no, arg_sign, sum_largest_numeric)
call register_canon(k_sum_largest, cone=sum_largest_canon)
k_cummax = reg('cummax', always, never, yes, no, arg_sign, cummax_numeric)
call register_canon(k_cummax, cone=cummax_canon)
k_dotsort = reg('dotsort', always, never, dotsort_incr, dotsort_decr, dotsort_sign, &
   dotsort_numeric)
call register_canon(k_dotsort, cone=dotsort_canon)
k_nonneg_wrap = reg('nonneg_wrap', always, always, yes, no, nonneg_sign, wrap_numeric)
call register_canon(k_nonneg_wrap, cone=wrap_canon, affine=.true.)
end subroutine init_atoms

recursive integer function reg(name, cvx, ccv, incr, decr, sgn, num) result(k)
character(len=*), intent(in) :: name
procedure(node_pred) :: cvx, ccv
procedure(node_arg_pred) :: incr, decr
procedure(node_sign) :: sgn
procedure(node_numeric) :: num
type(atom_rules) :: r
r = atom_rules()
r%name = name
r%atom_convex => cvx
r%atom_concave => ccv
r%incr => incr
r%decr => decr
r%sign => sgn
r%numeric => num
k = register_atom(r)
end function reg

! ---- common rules ----

recursive logical function always(id)
integer, intent(in) :: id
always = .true.
if (.false.) always = id > 0
end function always

recursive logical function never(id)
integer, intent(in) :: id
never = .false.
if (.false.) never = id > 0
end function never

recursive logical function yes(id, i)
integer, intent(in) :: id, i
yes = .true.
if (.false.) yes = id + i > 0
end function yes

recursive logical function no(id, i)
integer, intent(in) :: id, i
no = .false.
if (.false.) no = id + i > 0
end function no

recursive subroutine nonneg_sign(id, nn, np)
integer, intent(in) :: id
logical, intent(out) :: nn, np
nn = .true.
np = .false.
if (.false.) nn = id > 0
end subroutine nonneg_sign

!> the sign of the (first) argument
recursive subroutine arg_sign(id, nn, np)
integer, intent(in) :: id
logical, intent(out) :: nn, np
nn = is_nonneg_id(pool(id)%args(1))
np = is_nonpos_id(pool(id)%args(1))
end subroutine arg_sign

! ---- reductions along a dimension (cvxpy's AxisAtom) ----

!> shape of the reduction of an m x n argument along dim (0: all) with keepdims
recursive subroutine reduce_shape(m, n, dim, keepdims, rows, cols)
integer, intent(in) :: m, n, dim
logical, intent(in) :: keepdims
integer, intent(out) :: rows, cols
select case (dim)
case (0)
   rows = 1
   cols = 1
case (1)
   if (keepdims) then
      rows = 1
      cols = n
   else
      rows = n
      cols = 1
   end if
case (2)
   rows = m
   cols = 1
case default
   rows = 0
   cols = 0
   call raise_error(cvf_value_error, 'dim must be 1 or 2')
end select
end subroutine reduce_shape

!> the dim of a reduction of x: 0 when dim is absent, or when x is a vector reduced along
!> its length (a 1-d array in cvxpy)
recursive integer function reduce_dim(x, dim) result(d)
type(expr), intent(in) :: x
integer, intent(in), optional :: dim
d = 0
if (present(dim)) d = dim
if (d < 0 .or. d > 2) call raise_error(cvf_value_error, 'dim must be 1 or 2')
if (d == 1 .and. ncols(x) == 1) d = 0
if (d == 2 .and. nrows(x) == 1) d = 0
end function reduce_dim

!> t (the reduced shape) broadcast to the m x n shape of the argument: promote(t) for a full
!> reduction, otherwise each entry of t repeated along the reduced dimension (cvxpy's
!> reshape to keepdims shape and broadcasting)
recursive type(expr) function promote_reduced(t, dim, m, n) result(e)
type(expr), intent(in) :: t
integer, intent(in) :: dim, m, n
integer, allocatable :: lin(:)
integer :: i, j
if (dim == 0) then
   if (m*n == 1) then
      e = t
   else
      e = promote(t, m, n)
   end if
   return
end if
allocate (lin(m*n))
do j = 1, n
   do i = 1, m
      if (dim == 1) then
         lin(i + (j - 1)*m) = j
      else
         lin(i + (j - 1)*m) = i
      end if
   end do
end do
e = select_entries(t, lin, m, n)
end function promote_reduced

!> apply op (1 max, 2 min, 3 sum of the k largest with fraction) to the fibers of a
recursive function reduce_values(a, dim, rows, cols, op, k) result(v)
real(kind=dp), intent(in) :: a(:, :)
integer, intent(in) :: dim, rows, cols, op
real(kind=dp), intent(in), optional :: k
real(kind=dp), allocatable :: v(:, :)
real(kind=dp), allocatable :: r(:)
integer :: j
select case (dim)
case (0)
   r = [fiber(reshape(a, [size(a)]))]
case (1)
   allocate (r(size(a, 2)))
   do j = 1, size(a, 2)
      r(j) = fiber(a(:, j))
   end do
case default
   allocate (r(size(a, 1)))
   do j = 1, size(a, 1)
      r(j) = fiber(a(j, :))
   end do
end select
v = reshape(r, [rows, cols])
contains
   recursive real(kind=dp) function fiber(x)
   real(kind=dp), intent(in) :: x(:)
   select case (op)
   case (1)
      fiber = maxval(x)
   case (2)
      fiber = minval(x)
   case default
      fiber = sum_largest_value(x, k)
   end select
   end function fiber
end function reduce_values

!> sum of the floor(k) largest entries plus frac(k) times the next one (cvxpy's numeric)
recursive real(kind=dp) function sum_largest_value(x, k) result(s)
real(kind=dp), intent(in) :: x(:), k
real(kind=dp), allocatable :: y(:)
integer :: kf, n
y = sort_desc(x)
n = size(y)
kf = int(floor(k))
s = sum(y(1:min(kf, n)))
if (k - kf > 0.0_dp .and. kf < n) s = s + (k - kf)*y(kf + 1)
end function sum_largest_value

!> sorted copy in descending order (insertion sort: small arrays)
recursive function sort_desc(x) result(y)
real(kind=dp), intent(in) :: x(:)
real(kind=dp), allocatable :: y(:)
real(kind=dp) :: v
integer :: i, j
y = x
do i = 2, size(y)
   v = y(i)
   j = i - 1
   do while (j >= 1)
      if (y(j) >= v) exit
      y(j + 1) = y(j)
      j = j - 1
   end do
   y(j + 1) = v
end do
end function sort_desc

! ================================ abs ====================================================

!> elementwise absolute value
recursive type(expr) function abs_e(x) result(e)
type(expr), intent(in) :: x
call init_atoms()
e%id = new_node(k_abs, nrows(x), ncols(x), args=[x%id])
end function abs_e

recursive logical function abs_incr(id, i)
integer, intent(in) :: id, i
abs_incr = is_nonneg_id(pool(id)%args(i))
end function abs_incr

recursive logical function abs_decr(id, i)
integer, intent(in) :: id, i
abs_decr = is_nonpos_id(pool(id)%args(i))
end function abs_decr

recursive function abs_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
v = abs(vals(1)%a)
if (.false.) v = id
end function abs_numeric

!> cvxpy's abs_canon: t with t >= x, t >= -x
recursive subroutine abs_canon_expr(x, t, cons)
type(expr), intent(in) :: x
type(expr), intent(out) :: t
type(constraint), allocatable, intent(out) :: cons(:)
t = variable(nrows(x), ncols(x))
cons = [t >= x, t >= -x]
end subroutine abs_canon_expr

recursive subroutine abs_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
call abs_canon_expr(args(1), out, cons)
if (.false.) out%id = id
end subroutine abs_canon

! ================================ maximum / minimum ======================================

!> shape of the elementwise broadcast of the arguments (equal shapes or scalars)
recursive subroutine elem_shape(list, m, n)
type(expr), intent(in) :: list(:)
integer, intent(out) :: m, n
integer :: i
m = 1
n = 1
do i = 1, size(list)
   if (nsize(list(i)) == 1) cycle
   if (m*n == 1) then
      m = nrows(list(i))
      n = ncols(list(i))
   else if (nrows(list(i)) /= m .or. ncols(list(i)) /= n) then
      call raise_error(cvf_value_error, 'elementwise atom: arguments must have the same '// &
         'shape (or be scalars)')
   end if
end do
end subroutine elem_shape

!> elementwise maximum of two or more expressions of the same shape (scalars broadcast)
recursive type(expr) function maximum_list(list) result(e)
type(expr), intent(in) :: list(:)
integer :: m, n
call init_atoms()
if (size(list) < 2) call raise_error(cvf_value_error, 'maximum needs at least two arguments')
call elem_shape(list, m, n)
e%id = new_node(k_maximum, m, n, args=list%id)
end function maximum_list

recursive type(expr) function maximum_ee(a, b) result(e)
type(expr), intent(in) :: a, b
e = maximum_list([a, b])
end function maximum_ee

recursive type(expr) function maximum_er0(a, b) result(e)
type(expr), intent(in) :: a
real(kind=dp), intent(in) :: b
e = maximum_list([a, constant(b)])
end function maximum_er0

recursive type(expr) function maximum_r0e(a, b) result(e)
real(kind=dp), intent(in) :: a
type(expr), intent(in) :: b
e = maximum_list([constant(a), b])
end function maximum_r0e

!> elementwise minimum of two or more expressions
recursive type(expr) function minimum_list(list) result(e)
type(expr), intent(in) :: list(:)
integer :: m, n
call init_atoms()
if (size(list) < 2) call raise_error(cvf_value_error, 'minimum needs at least two arguments')
call elem_shape(list, m, n)
e%id = new_node(k_minimum, m, n, args=list%id)
end function minimum_list

recursive type(expr) function minimum_ee(a, b) result(e)
type(expr), intent(in) :: a, b
e = minimum_list([a, b])
end function minimum_ee

recursive type(expr) function minimum_er0(a, b) result(e)
type(expr), intent(in) :: a
real(kind=dp), intent(in) :: b
e = minimum_list([a, constant(b)])
end function minimum_er0

recursive type(expr) function minimum_r0e(a, b) result(e)
real(kind=dp), intent(in) :: a
type(expr), intent(in) :: b
e = minimum_list([constant(a), b])
end function minimum_r0e

!> cvxpy's pos(x) = maximum(x, 0)
recursive type(expr) function pos(x) result(e)
type(expr), intent(in) :: x
e = maximum_list([x, constant(0.0_dp)])
end function pos

!> cvxpy's neg(x) = -minimum(x, 0) (the negative part, nonnegative)
recursive type(expr) function neg_part(x) result(e)
type(expr), intent(in) :: x
e = -minimum_list([x, constant(0.0_dp)])
end function neg_part

!> cvxpy's scalene(x, alpha, beta) = alpha pos(x) + beta neg(x)
recursive type(expr) function scalene(x, alpha, beta) result(e)
type(expr), intent(in) :: x
real(kind=dp), intent(in) :: alpha, beta
e = alpha*pos(x) + beta*neg_part(x)
end function scalene

recursive subroutine maximum_sign(id, nn, np)
integer, intent(in) :: id
logical, intent(out) :: nn, np
integer :: i
integer, allocatable :: a(:)
a = pool(id)%args
nn = .false.
np = .true.
do i = 1, size(a)
   nn = nn .or. is_nonneg_id(a(i))
   np = np .and. is_nonpos_id(a(i))
end do
end subroutine maximum_sign

recursive subroutine minimum_sign(id, nn, np)
integer, intent(in) :: id
logical, intent(out) :: nn, np
integer :: i
integer, allocatable :: a(:)
a = pool(id)%args
nn = .true.
np = .false.
do i = 1, size(a)
   nn = nn .and. is_nonneg_id(a(i))
   np = np .or. is_nonpos_id(a(i))
end do
end subroutine minimum_sign

recursive function elem_reduce(id, vals, mx) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
logical, intent(in) :: mx
real(kind=dp), allocatable :: v(:, :)
integer :: i
allocate (v(pool(id)%rows, pool(id)%cols))
if (size(vals(1)%a) == 1) then
   v = vals(1)%a(1, 1)
else
   v = vals(1)%a
end if
do i = 2, size(vals)
   if (size(vals(i)%a) == 1) then
      if (mx) then
         v = max(v, vals(i)%a(1, 1))
      else
         v = min(v, vals(i)%a(1, 1))
      end if
   else
      if (mx) then
         v = max(v, vals(i)%a)
      else
         v = min(v, vals(i)%a)
      end if
   end if
end do
end function elem_reduce

recursive function maximum_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
v = elem_reduce(id, vals, .true.)
end function maximum_numeric

recursive function minimum_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
v = elem_reduce(id, vals, .false.)
end function minimum_numeric

!> cvxpy's maximum_canon: t with t >= arg for each argument
recursive subroutine maximum_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
integer :: i, m, n
m = pool(id)%rows
n = pool(id)%cols
out = variable(m, n)
allocate (cons(size(args)))
do i = 1, size(args)
   cons(i) = out >= args(i)
end do
end subroutine maximum_canon

!> cvxpy's minimum_canon: -maximum_canon(maximum(-args))
recursive subroutine minimum_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
type(expr) :: t
integer :: i, m, n
m = pool(id)%rows
n = pool(id)%cols
t = variable(m, n)
allocate (cons(size(args)))
do i = 1, size(args)
   cons(i) = t >= -args(i)
end do
out = -t
end subroutine minimum_canon

! ================================ max / min ==============================================

!> largest entry of x, or along dim (1: of each column, 2: of each row)
recursive type(expr) function max_e(x, dim, keepdims) result(e)
type(expr), intent(in) :: x
integer, intent(in), optional :: dim
logical, intent(in), optional :: keepdims
e = axis_node(k_max, x, dim, keepdims, 'max')
end function max_e

!> smallest entry of x, or along dim
recursive type(expr) function min_e(x, dim, keepdims) result(e)
type(expr), intent(in) :: x
integer, intent(in), optional :: dim
logical, intent(in), optional :: keepdims
e = axis_node(k_min, x, dim, keepdims, 'min')
end function min_e

recursive type(expr) function axis_node(kind, x, dim, keepdims, name, rpar) result(e)
integer, intent(in) :: kind
type(expr), intent(in) :: x
integer, intent(in), optional :: dim
logical, intent(in), optional :: keepdims
character(len=*), intent(in) :: name
real(kind=dp), intent(in), optional :: rpar(:)
integer :: d, m, n, k
logical :: keep
call init_atoms()
k = kind
if (k == 0) then
   if (name == 'max') k = k_max
   if (name == 'min') k = k_min
   if (name == 'sum_largest') k = k_sum_largest
end if
keep = .false.
if (present(keepdims)) keep = keepdims
d = reduce_dim(x, dim)
call reduce_shape(nrows(x), ncols(x), d, keep, m, n)
if (present(rpar)) then
   e%id = new_node(k, m, n, args=[x%id], ipar=[d, merge(1, 0, keep)], rpar=rpar)
else
   e%id = new_node(k, m, n, args=[x%id], ipar=[d, merge(1, 0, keep)])
end if
end function axis_node

recursive function max_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
v = reduce_values(vals(1)%a, pool(id)%ipar(1), pool(id)%rows, pool(id)%cols, 1)
end function max_numeric

recursive function min_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
v = reduce_values(vals(1)%a, pool(id)%ipar(1), pool(id)%rows, pool(id)%cols, 2)
end function min_numeric

!> cvxpy's max_canon: t of the reduced shape with x <= t (broadcast)
recursive subroutine max_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
integer :: d, m, n
d = pool(id)%ipar(1)
m = pool(id)%rows
n = pool(id)%cols
out = variable(m, n)
cons = [args(1) <= promote_reduced(out, d, nrows(args(1)), ncols(args(1)))]
end subroutine max_canon

!> cvxpy's min_canon: -max_canon(max(-x))
recursive subroutine min_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
type(expr) :: t
integer :: d, m, n
d = pool(id)%ipar(1)
m = pool(id)%rows
n = pool(id)%cols
t = variable(m, n)
cons = [-args(1) <= promote_reduced(t, d, nrows(args(1)), ncols(args(1)))]
out = -t
end subroutine min_canon

!> cvxpy's ptp(x) = nonneg_wrap(max(x) - min(x)) (peak to peak), along dim
recursive type(expr) function ptp(x, dim, keepdims) result(e)
type(expr), intent(in) :: x
integer, intent(in), optional :: dim
logical, intent(in), optional :: keepdims
type(expr) :: d
d = max_e(x, dim, keepdims) - min_e(x, dim, keepdims)
e%id = new_node(k_nonneg_wrap, nrows(d), ncols(d), args=[d%id])
end function ptp

!> cvxpy's nonneg_wrap: the identity, asserting a nonnegative sign
recursive function wrap_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
v = vals(1)%a
if (.false.) v = id
end function wrap_numeric

recursive subroutine wrap_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
out = args(1)
allocate (cons(0))
if (.false.) out%id = id
end subroutine wrap_canon

! ================================ sum_largest ============================================

!> sum of the k largest entries of x (k > 0 may be fractional), or along dim
recursive type(expr) function sum_largest(x, k, dim, keepdims) result(e)
type(expr), intent(in) :: x
real(kind=dp), intent(in) :: k
integer, intent(in), optional :: dim
logical, intent(in), optional :: keepdims
if (k <= 0.0_dp) call raise_error(cvf_value_error, 'Second argument must be a positive number.')
e = axis_node(0, x, dim, keepdims, 'sum_largest', rpar=[k])
end function sum_largest

!> sum of the k smallest entries: -sum_largest(-x, k)
recursive type(expr) function sum_smallest(x, k, dim, keepdims) result(e)
type(expr), intent(in) :: x
real(kind=dp), intent(in) :: k
integer, intent(in), optional :: dim
logical, intent(in), optional :: keepdims
e = -sum_largest(-x, k, dim, keepdims)
end function sum_smallest

!> cvxpy's cvar(x, beta) = sum_largest(x, k)/k, k = (1 - beta) n: the mean of the largest
!> (1 - beta) fraction of the entries of the vector x
recursive type(expr) function cvar(x, beta) result(e)
type(expr), intent(in) :: x
real(kind=dp), intent(in) :: beta
real(kind=dp) :: k
if (.not. (beta >= 0.0_dp .and. beta < 1.0_dp)) call raise_error(cvf_value_error, &
   'The probability level beta must be in the range [0, 1)')
if (ncols(x) /= 1) call raise_error(cvf_value_error, 'cvar input must be a vector')
k = (1.0_dp - beta)*nrows(x)
e = sum_largest(x, k)/k
end function cvar

recursive function sum_largest_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
v = reduce_values(vals(1)%a, pool(id)%ipar(1), pool(id)%rows, pool(id)%cols, 3, &
   pool(id)%rpar(1))
end function sum_largest_numeric

!> cvxpy's sum_largest_canon: sum(t, axis) + k q with x <= t + q (broadcast), t >= 0
recursive subroutine sum_largest_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
type(expr) :: t, q, x
integer :: d, m, n
real(kind=dp) :: k
logical :: keep
d = pool(id)%ipar(1)
keep = pool(id)%ipar(2) == 1
m = pool(id)%rows
n = pool(id)%cols
k = pool(id)%rpar(1)
x = args(1)
t = variable(nrows(x), ncols(x))
q = variable(m, n)
if (d == 0) then
   out = sum(t) + k*q
else
   out = sum(t, dim=d, keepdims=keep) + k*q
end if
cons = [x <= t + promote_reduced(q, d, nrows(x), ncols(x)), t >= 0.0_dp]
end subroutine sum_largest_canon

! ================================ cummax =================================================

!> cumulative maximum along dim (1, the default: down each column; 2: along each row)
recursive type(expr) function cummax(x, dim) result(e)
type(expr), intent(in) :: x
integer, intent(in), optional :: dim
integer :: d
call init_atoms()
d = 1
if (present(dim)) d = dim
if (d /= 1 .and. d /= 2) call raise_error(cvf_value_error, 'cummax: dim must be 1 or 2')
e%id = new_node(k_cummax, nrows(x), ncols(x), args=[x%id], ipar=[d])
end function cummax

recursive function cummax_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
integer :: i
v = vals(1)%a
if (pool(id)%ipar(1) == 1) then
   do i = 2, size(v, 1)
      v(i, :) = max(v(i, :), v(i - 1, :))
   end do
else
   do i = 2, size(v, 2)
      v(:, i) = max(v(:, i), v(:, i - 1))
   end do
end if
end function cummax_numeric

!> cvxpy's cummax_canon: Y with X <= Y and Y(k-1) <= Y(k) along the axis
recursive subroutine cummax_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
type(expr) :: y
integer :: d, m, n
d = pool(id)%ipar(1)
m = pool(id)%rows
n = pool(id)%cols
if ((d == 1 .and. m == 1) .or. (d == 2 .and. n == 1)) then
   out = args(1)
   allocate (cons(0))
   return
end if
y = variable(m, n)
if (d == 1) then
   cons = [args(1) <= y, slice(y, 1, m - 1, 1, n) <= slice(y, 2, m, 1, n)]
else
   cons = [args(1) <= y, slice(y, 1, m, 1, n - 1) <= slice(y, 1, m, 2, n)]
end if
out = y
end subroutine cummax_canon

! ================================ dotsort ================================================

!> <sort(vec(x)), sort(w padded with zeros)>, w constant with at most size(x) entries
recursive type(expr) function dotsort_ee(x, w) result(e)
type(expr), intent(in) :: x, w
call init_atoms()
if (.not. is_constant_id(w%id)) call raise_error(cvf_value_error, &
   'The W argument must be constant.')
if (nsize(x) < nsize(w)) call raise_error(cvf_value_error, &
   'The size of of W must be less or equal to the size of X.')
e%id = new_node(k_dotsort, 1, 1, args=[x%id, w%id])
end function dotsort_ee

recursive type(expr) function dotsort_er(x, w) result(e)
type(expr), intent(in) :: x
real(kind=dp), intent(in) :: w(:)
e = dotsort_ee(x, constant(w))
end function dotsort_er

recursive logical function dotsort_incr(id, i)
integer, intent(in) :: id, i
dotsort_incr = is_nonneg_id(pool(id)%args(2))
if (.false.) dotsort_incr = i > 0
end function dotsort_incr

recursive logical function dotsort_decr(id, i)
integer, intent(in) :: id, i
dotsort_decr = is_nonpos_id(pool(id)%args(2))
if (.false.) dotsort_decr = i > 0
end function dotsort_decr

recursive subroutine dotsort_sign(id, nn, np)
integer, intent(in) :: id
logical, intent(out) :: nn, np
logical :: xp, xn, wp, wn
xp = is_nonneg_id(pool(id)%args(1))
xn = is_nonpos_id(pool(id)%args(1))
wp = is_nonneg_id(pool(id)%args(2))
wn = is_nonpos_id(pool(id)%args(2))
nn = (xp .and. wp) .or. (xn .and. wn)
np = (xn .and. wp) .or. (xp .and. wn)
end subroutine dotsort_sign

recursive function dotsort_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
real(kind=dp), allocatable :: x(:), w(:)
allocate (w(size(vals(1)%a)))
w = 0.0_dp
w(1:size(vals(2)%a)) = reshape(vals(2)%a, [size(vals(2)%a)])
x = sort_desc(reshape(vals(1)%a, [size(vals(1)%a)]))
w = sort_desc(w)
allocate (v(1, 1))
v(1, 1) = dot_product(x, w)
if (.false.) v = id
end function dotsort_numeric

!> cvxpy's dotsort_canon: sum(t) + q w_counts with vec(x) w_unique' <= t + q, t >= 0
recursive subroutine dotsort_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
type(expr) :: t, q, x, wu, outer
real(kind=dp), allocatable :: w(:), wun(:), cnt(:)
integer :: nx, nu, i
x = args(1)
nx = nsize(x)
w = value_vec(args(2))
if (pool(args(2)%id)%kind == k_constant) then
   ! numpy's unique: sorted unique values and their counts
   w = sort_desc(w)
   w = w(size(w):1:-1)
   allocate (wun(0), cnt(0))
   do i = 1, size(w)
      if (i > 1) then
         if (w(i) == w(i - 1)) then
            cnt(size(cnt)) = cnt(size(cnt)) + 1.0_dp
            cycle
         end if
      end if
      wun = [wun, w(i)]
      cnt = [cnt, 1.0_dp]
   end do
   wu = constant(reshape(wun, [1, size(wun)]))
else
   allocate (cnt(size(w)))
   cnt = 1.0_dp
   wu = reshape(args(2), [1, nsize(args(2))])
end if
nu = size(cnt)
t = variable(nx, 1)
q = variable(1, nu)
out = sum(t) + matmul(q, cnt)
outer = matmul(vec(x), wu)
cons = [outer <= matmul(t, constant(reshape([(1.0_dp, i=1, nu)], [1, nu]))) + &
   matmul(constant(reshape([(1.0_dp, i=1, nx)], [nx, 1])), q), t >= 0.0_dp]
if (.false.) out%id = id
end subroutine dotsort_canon

end module cvf_atoms_pwl
