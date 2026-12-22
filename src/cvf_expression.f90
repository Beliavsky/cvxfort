!> Expression system: the node pool, leaves (variables, parameters, constants), the sign,
!> curvature and monotonicity analysis (disciplined convex programming rules) and the numeric
!> evaluation of expressions.  Translated from cvxpy expressions/expression.py, leaf.py,
!> variable.py, constants/constant.py, constants/parameter.py, atoms/atom.py,
!> atoms/affine/affine_atom.py, atoms/affine/binary_operators.py and utilities/sign.py,
!> curvature.py.
!>
!> An expression is a handle, type(expr), holding the index of a node in a module-level pool.
!> Nodes are immutable once created (apart from the values of leaves and the caches of the
!> DCP analysis), so handles can be copied freely and subexpressions shared.  Shapes are
!> (rows, cols): scalars are 1 x 1 and vectors n x 1; data are stored column-major, which is
!> cvxpy's order='F'.
!>
!> Atom kinds: the affine atoms are core kinds (k_add ... k_linmap) whose rules are coded here
!> and whose coefficients are built in cvf_linop.  Nonlinear atoms are registered at run time
!> with register_atom (kinds >= k_first_atom), each supplying its DCP rules and numeric value
!> as procedure pointers; their canonicalizers are registered in cvf_canon.  See
!> doc/adding_atoms.md (and cvf_atoms_quad for a worked example).
!>
!> Caution for code in this and other modules: new_node may reallocate the pool, so never hold
!> a pointer or an associate name to pool(i), and never pass pool components as actual
!> arguments to a procedure that creates nodes (copy them to locals first).
module cvf_expression
use cvf_kinds, only: dp, nan, raise_error, cvf_value_error, cvf_type_error, is_nan
use cvf_sparse, only: csc_matrix, csc_to_dense
use cvf_linalg, only: eigh
implicit none
private

! ---- node kinds -------------------------------------------------------------------------
integer, parameter, public :: k_variable = 1   !< variable leaf
integer, parameter, public :: k_parameter = 2  !< parameter leaf (a constant with a settable value)
integer, parameter, public :: k_constant = 3   !< constant leaf (dense or sparse data)
integer, parameter, public :: k_add = 10       !< sum of the args (scalars are broadcast)
integer, parameter, public :: k_neg = 11       !< -arg
integer, parameter, public :: k_multiply = 12  !< elementwise product (scalars broadcast)
integer, parameter, public :: k_matmul = 13    !< matrix product
integer, parameter, public :: k_div = 14       !< arg1 / arg2 elementwise, arg2 constant
integer, parameter, public :: k_index = 15     !< selection: vec(out) = vec(arg)(ipar)
integer, parameter, public :: k_transpose = 16 !< transpose
integer, parameter, public :: k_reshape = 17   !< reshape in column-major order
integer, parameter, public :: k_sum = 18       !< sum: ipar(1) = 0 all, 1 columns, 2 rows
integer, parameter, public :: k_hstack = 19    !< horizontal concatenation
integer, parameter, public :: k_vstack = 20    !< vertical concatenation
integer, parameter, public :: k_trace = 21     !< trace
integer, parameter, public :: k_diag_vec = 22  !< vector -> diagonal matrix, ipar(1) = k
integer, parameter, public :: k_diag_mat = 23  !< matrix -> k-th diagonal, ipar(1) = k
integer, parameter, public :: k_upper_tri = 24 !< strictly upper triangle, row by row
integer, parameter, public :: k_kron = 25      !< Kronecker product (one arg constant)
integer, parameter, public :: k_conv = 26      !< 1-d full convolution (one arg constant)
integer, parameter, public :: k_cumsum = 27    !< cumulative sum along ipar(1) (1 down columns)
integer, parameter, public :: k_promote = 28   !< scalar -> shape
integer, parameter, public :: k_linmap = 29    !< vec(out) = sdata * vec(arg): any linear map
integer, parameter, public :: k_quad_symbolic = 40 !< SymbolicQuadForm(x, P): canonical QP term
integer, parameter, public :: k_first_atom = 100   !< first kind of the registered atoms

! sign codes returned by sign_of
integer, parameter, public :: sign_unknown = 0, sign_nonneg = 1, sign_nonpos = 2, sign_zero = 3

!> a dense matrix, used to pass argument values to the numeric functions of atoms
type, public :: dense_array
   real(kind=dp), allocatable :: a(:, :)
end type dense_array

!> a node of the expression graph
type, public :: node_t
   integer :: kind = 0
   integer :: rows = 1, cols = 1
   integer, allocatable :: args(:)          !< ids of the argument nodes
   integer, allocatable :: ipar(:)          !< integer data of the atom
   real(kind=dp), allocatable :: rpar(:)    !< real data of the atom
   real(kind=dp), allocatable :: data(:, :) !< constant data, parameter or variable value
   logical :: sparse = .false.              !< constant stored in sdata
   type(csc_matrix) :: sdata                !< sparse constant data / linear map / quad matrix
   integer :: leaf_id = 0                   !< unique id of variables and parameters
   character(len=:), allocatable :: name
   ! leaf attributes
   logical :: nonneg = .false., nonpos = .false., symmetric = .false., psd = .false.
   logical :: nsd = .false., boolean = .false., integral = .false.
   logical :: pos = .false.  !< positive leaf (cvxpy's pos=True; implies nonneg), for DGP
   real(kind=dp), allocatable :: lb(:, :), ub(:, :) !< bounds, 1 x 1 (scalar) or full shape
   ! caches of the DCP analysis (-1: not computed)
   integer :: c_const = -1, c_cvx = -1, c_ccv = -1, c_sign = -1
   ! caches of the analysis inside a DPP scope (parameters are not constant) and of
   ! the presence of parameters
   integer :: c_const_d = -1, c_cvx_d = -1, c_ccv_d = -1, c_param = -1
end type node_t

!> handle of an expression
type, public :: expr
   integer :: id = 0
contains
   procedure :: value => tb_value
   procedure :: value_vec => tb_value_vec
   procedure :: value_scalar => tb_value_scalar
   procedure, private :: tb_set_value0, tb_set_value1, tb_set_value2
   generic :: set_value => tb_set_value0, tb_set_value1, tb_set_value2
   procedure :: rows => tb_rows
   procedure :: cols => tb_cols
   procedure :: size => tb_size
   procedure :: is_scalar => tb_is_scalar
   procedure :: is_constant => tb_is_constant
   procedure :: is_affine => tb_is_affine
   procedure :: is_convex => tb_is_convex
   procedure :: is_concave => tb_is_concave
   procedure :: is_dcp => tb_is_dcp
   procedure :: is_dpp => tb_is_dpp
   procedure :: is_quadratic => tb_is_quadratic
   procedure :: is_nonneg => tb_is_nonneg
   procedure :: is_nonpos => tb_is_nonpos
   procedure :: curvature => tb_curvature
   procedure :: sign => tb_sign
   procedure :: name => tb_name
end type expr

abstract interface
   recursive logical function node_pred(id)
      integer, intent(in) :: id
   end function node_pred
   recursive logical function node_arg_pred(id, i)
      integer, intent(in) :: id, i
   end function node_arg_pred
   recursive subroutine node_sign(id, nonneg, nonpos)
      integer, intent(in) :: id
      logical, intent(out) :: nonneg, nonpos
   end subroutine node_sign
   recursive function node_numeric(id, vals) result(v)
      import :: dp, dense_array
      integer, intent(in) :: id
      type(dense_array), intent(in) :: vals(:)
      real(kind=dp), allocatable :: v(:, :)
   end function node_numeric
end interface

!> DCP rules and numeric value of a registered (nonlinear) atom, cvxpy's Atom methods
type, public :: atom_rules
   character(len=32) :: name = ''
   procedure(node_pred), pointer, nopass :: atom_convex => null()  !< is_atom_convex
   procedure(node_pred), pointer, nopass :: atom_concave => null() !< is_atom_concave
   procedure(node_arg_pred), pointer, nopass :: incr => null()     !< is_incr(idx)
   procedure(node_arg_pred), pointer, nopass :: decr => null()     !< is_decr(idx)
   procedure(node_sign), pointer, nopass :: sign => null()         !< sign_from_args
   procedure(node_numeric), pointer, nopass :: numeric => null()   !< numeric(values)
   procedure(node_pred), pointer, nopass :: quadratic => null()    !< is_quadratic (optional)
   procedure(node_pred), pointer, nopass :: quad_term => null()    !< has_quadratic_term (opt.)
end type atom_rules

public :: node_pred, node_arg_pred, node_sign, node_numeric
type(node_t), allocatable, target, public, protected :: pool(:)
integer, public, protected :: npool = 0
type(atom_rules), allocatable, public, protected :: atom_table(:)
integer, save :: natoms = 0
integer, save :: next_leaf_id = 0
logical, save :: dpp_on = .false.   !< cvxpy's scopes.dpp_scope() is active

public :: new_node, variable, parameter, constant, set_value, value, value_vec, value_scalar, &
   evaluate, register_atom, reset_expressions, node_shape_check, &
   is_constant_id, is_affine_id, is_convex_id, is_concave_id, is_dcp_id, is_quadratic_id, &
   has_quadratic_term_id, is_nonneg_id, is_nonpos_id, sign_of, is_incr_id, is_decr_id, &
   is_psd_id, is_nsd_id, is_symmetric_id, collect_leaves, leaf_size, has_dim_reducing_attr, &
   kind_name, curvature_name, sign_name, set_leaf_value_internal, constant_data, vecf, &
   expr_of, nrows, ncols, nsize, is_scalar_id, copy_with_args, set_dpp_scope, &
   dpp_scope_active, has_param_id, is_param_affine_id, is_param_free_id, is_dpp_id, &
   is_atom_convex_id, is_atom_concave_id

interface constant
   module procedure constant_0, constant_1, constant_2, constant_sp
end interface constant

interface set_value
   module procedure set_value0, set_value1, set_value2
end interface set_value

contains

! ================================ pool ===================================================

recursive subroutine ensure_capacity(n)
integer, intent(in) :: n
type(node_t), allocatable :: tmp(:)
integer :: newsize, i
if (.not. allocated(pool)) allocate (pool(max(1024, n)))
if (size(pool) >= n) return
newsize = max(2*size(pool), n)
allocate (tmp(newsize))
do i = 1, npool
   call move_node(pool(i), tmp(i))
end do
call move_alloc(tmp, pool)
end subroutine ensure_capacity

recursive subroutine move_node(a, b)
type(node_t), intent(inout) :: a
type(node_t), intent(inout) :: b
b%kind = a%kind
b%rows = a%rows
b%cols = a%cols
if (allocated(a%args)) call move_alloc(a%args, b%args)
if (allocated(a%ipar)) call move_alloc(a%ipar, b%ipar)
if (allocated(a%rpar)) call move_alloc(a%rpar, b%rpar)
if (allocated(a%data)) call move_alloc(a%data, b%data)
b%sparse = a%sparse
b%sdata%m = a%sdata%m
b%sdata%n = a%sdata%n
if (allocated(a%sdata%colptr)) call move_alloc(a%sdata%colptr, b%sdata%colptr)
if (allocated(a%sdata%rowval)) call move_alloc(a%sdata%rowval, b%sdata%rowval)
if (allocated(a%sdata%nzval)) call move_alloc(a%sdata%nzval, b%sdata%nzval)
b%leaf_id = a%leaf_id
if (allocated(a%name)) call move_alloc(a%name, b%name)
b%nonneg = a%nonneg
b%nonpos = a%nonpos
b%symmetric = a%symmetric
b%psd = a%psd
b%nsd = a%nsd
b%boolean = a%boolean
b%integral = a%integral
b%pos = a%pos
if (allocated(a%lb)) call move_alloc(a%lb, b%lb)
if (allocated(a%ub)) call move_alloc(a%ub, b%ub)
b%c_const = a%c_const
b%c_cvx = a%c_cvx
b%c_ccv = a%c_ccv
b%c_sign = a%c_sign
b%c_const_d = a%c_const_d
b%c_cvx_d = a%c_cvx_d
b%c_ccv_d = a%c_ccv_d
b%c_param = a%c_param
end subroutine move_node

!> create a node and return its id; all inputs are copied before the pool may grow
recursive integer function new_node(kind, rows, cols, args, ipar, rpar, data, sdata) result(id)
integer, intent(in) :: kind, rows, cols
integer, intent(in), optional :: args(:), ipar(:)
real(kind=dp), intent(in), optional :: rpar(:), data(:, :)
type(csc_matrix), intent(in), optional :: sdata
integer :: k, r, c
integer, allocatable :: a(:), ip(:)
real(kind=dp), allocatable :: rp(:), d(:, :)
type(csc_matrix) :: s
logical :: has_s
k = kind
r = rows
c = cols
if (present(args)) a = args
if (present(ipar)) ip = ipar
if (present(rpar)) rp = rpar
if (present(data)) d = data
has_s = present(sdata)
if (has_s) s = sdata
if (r < 0 .or. c < 0) call raise_error(cvf_value_error, 'new_node: negative dimension')
call ensure_capacity(npool + 1)
npool = npool + 1
id = npool
pool(id) = node_t()
pool(id)%kind = k
pool(id)%rows = r
pool(id)%cols = c
if (allocated(a)) then
   call move_alloc(a, pool(id)%args)
else
   allocate (pool(id)%args(0))
end if
if (allocated(ip)) call move_alloc(ip, pool(id)%ipar)
if (allocated(rp)) call move_alloc(rp, pool(id)%rpar)
if (allocated(d)) call move_alloc(d, pool(id)%data)
if (has_s) pool(id)%sdata = s
end function new_node

!> a copy of node id (same kind, shape and data) with other arguments
recursive integer function copy_with_args(id, args) result(nid)
integer, intent(in) :: id
integer, intent(in) :: args(:)
integer :: k, m, n
integer, allocatable :: a(:), ip(:)
real(kind=dp), allocatable :: rp(:), d(:, :)
type(csc_matrix) :: s
a = args
k = pool(id)%kind
m = pool(id)%rows
n = pool(id)%cols
if (allocated(pool(id)%ipar)) ip = pool(id)%ipar
if (allocated(pool(id)%rpar)) rp = pool(id)%rpar
if (allocated(pool(id)%data)) d = pool(id)%data
s = pool(id)%sdata
nid = new_node(k, m, n, args=a, sdata=s)
if (allocated(ip)) call move_alloc(ip, pool(nid)%ipar)
if (allocated(rp)) call move_alloc(rp, pool(nid)%rpar)
if (allocated(d)) call move_alloc(d, pool(nid)%data)
pool(nid)%sparse = pool(id)%sparse
end function copy_with_args

!> forget all expressions and constraints' expressions (handles become invalid);
!> registered atoms are kept
recursive subroutine reset_expressions()
npool = 0
end subroutine reset_expressions

!> register a nonlinear atom; returns its kind
recursive integer function register_atom(rules) result(kind)
type(atom_rules), intent(in) :: rules
type(atom_rules), allocatable :: tmp(:)
if (.not. allocated(atom_table)) allocate (atom_table(16))
if (natoms == size(atom_table)) then
   allocate (tmp(2*natoms))
   tmp(1:natoms) = atom_table(1:natoms)
   call move_alloc(tmp, atom_table)
end if
natoms = natoms + 1
atom_table(natoms) = rules
kind = k_first_atom + natoms - 1
end function register_atom

recursive type(expr) function expr_of(id) result(e)
integer, intent(in) :: id
e%id = id
end function expr_of

recursive pure function vecf(a) result(v)
real(kind=dp), intent(in) :: a(:, :)
real(kind=dp), allocatable :: v(:)
v = reshape(a, [size(a)])
end function vecf

! ================================ leaves =================================================

!> cvxpy's Variable: a (rows x cols) variable (default scalar) with optional attributes;
!> lb, ub: bounds, of size 1 (the same for all entries) or rows*cols (column-major)
!> pos: positive variable (cvxpy's pos=True, needed by geometric programs); it is also nonneg
recursive function variable(rows, cols, name, nonneg, nonpos, symmetric, psd, nsd, boolean, integer, &
   lb, ub, pos) result(e)
integer, intent(in), optional :: rows, cols
character(len=*), intent(in), optional :: name
logical, intent(in), optional :: nonneg, nonpos, symmetric, psd, nsd, boolean, integer
logical, intent(in), optional :: pos
real(kind=dp), intent(in), optional :: lb(:), ub(:)
type(expr) :: e
integer :: m, n, id
character(len=24) :: buf
m = 1
n = 1
if (present(rows)) m = rows
if (present(cols)) n = cols
id = new_node(k_variable, m, n)
next_leaf_id = next_leaf_id + 1
pool(id)%leaf_id = next_leaf_id
if (present(name)) then
   pool(id)%name = name
else
   write (buf, '(a,i0)') 'var', next_leaf_id
   pool(id)%name = trim(buf)
end if
if (present(nonneg)) pool(id)%nonneg = nonneg
if (present(nonpos)) pool(id)%nonpos = nonpos
if (present(symmetric)) pool(id)%symmetric = symmetric
if (present(psd)) pool(id)%psd = psd
if (present(nsd)) pool(id)%nsd = nsd
if (present(boolean)) pool(id)%boolean = boolean
if (present(integer)) pool(id)%integral = integer
if (present(pos)) pool(id)%pos = pos
if (pool(id)%pos) pool(id)%nonneg = .true.
if ((pool(id)%symmetric .or. pool(id)%psd .or. pool(id)%nsd) .and. m /= n) &
   call raise_error(cvf_value_error, 'variable: symmetric/psd/nsd variables must be square')
if (present(lb)) pool(id)%lb = bound_array(lb, m, n)
if (present(ub)) pool(id)%ub = bound_array(ub, m, n)
e%id = id
end function variable

recursive function bound_array(b, m, n) result(a)
real(kind=dp), intent(in) :: b(:)
integer, intent(in) :: m, n
real(kind=dp), allocatable :: a(:, :)
if (size(b) == 1) then
   a = reshape(b, [1, 1])
else if (size(b) == m*n) then
   a = reshape(b, [m, n])
else
   call raise_error(cvf_value_error, 'variable: bounds must have size 1 or rows*cols')
end if
end function bound_array

!> cvxpy's Parameter: a constant whose value is set with set_value (or %set_value);
!> pos: positive parameter (cvxpy's pos=True, for DGP), also nonneg
recursive function parameter(rows, cols, name, nonneg, nonpos, pos) result(e)
integer, intent(in), optional :: rows, cols
character(len=*), intent(in), optional :: name
logical, intent(in), optional :: nonneg, nonpos
logical, intent(in), optional :: pos
type(expr) :: e
integer :: m, n, id
character(len=24) :: buf
m = 1
n = 1
if (present(rows)) m = rows
if (present(cols)) n = cols
id = new_node(k_parameter, m, n)
next_leaf_id = next_leaf_id + 1
pool(id)%leaf_id = next_leaf_id
if (present(name)) then
   pool(id)%name = name
else
   write (buf, '(a,i0)') 'param', next_leaf_id
   pool(id)%name = trim(buf)
end if
if (present(nonneg)) pool(id)%nonneg = nonneg
if (present(nonpos)) pool(id)%nonpos = nonpos
if (present(pos)) pool(id)%pos = pos
if (pool(id)%pos) pool(id)%nonneg = .true.
e%id = id
end function parameter

recursive type(expr) function constant_0(x) result(e)
real(kind=dp), intent(in) :: x
e%id = new_node(k_constant, 1, 1, data=reshape([x], [1, 1]))
end function constant_0

!> a vector constant is a column (n x 1)
recursive type(expr) function constant_1(x) result(e)
real(kind=dp), intent(in) :: x(:)
e%id = new_node(k_constant, size(x), 1, data=reshape(x, [size(x), 1]))
end function constant_1

recursive type(expr) function constant_2(x) result(e)
real(kind=dp), intent(in) :: x(:, :)
e%id = new_node(k_constant, size(x, 1), size(x, 2), data=x)
end function constant_2

recursive type(expr) function constant_sp(x) result(e)
type(csc_matrix), intent(in) :: x
e%id = new_node(k_constant, x%m, x%n, sdata=x)
pool(e%id)%sparse = .true.
end function constant_sp

!> dense data of a constant or parameter node
recursive function constant_data(id) result(d)
integer, intent(in) :: id
real(kind=dp), allocatable :: d(:, :)
if (pool(id)%sparse) then
   d = csc_to_dense(pool(id)%sdata)
else if (allocated(pool(id)%data)) then
   d = pool(id)%data
else
   allocate (d(pool(id)%rows, pool(id)%cols))
   d = nan()
end if
end function constant_data

!> set the value of a parameter (or variable), checking the shape and sign attributes
recursive subroutine set_value2(e, v)
type(expr), intent(in) :: e
real(kind=dp), intent(in) :: v(:, :)
integer :: id
id = e%id
if (pool(id)%kind /= k_parameter .and. pool(id)%kind /= k_variable) &
   call raise_error(cvf_type_error, 'set_value: only parameters and variables have values')
if (size(v, 1) /= pool(id)%rows .or. size(v, 2) /= pool(id)%cols) &
   call raise_error(cvf_value_error, 'set_value: invalid dimensions for '//pool(id)%name)
if (pool(id)%kind == k_parameter) then
   if (pool(id)%nonneg .and. any(v < 0.0_dp)) &
      call raise_error(cvf_value_error, 'Parameter value must be nonnegative.')
   if (pool(id)%nonpos .and. any(v > 0.0_dp)) &
      call raise_error(cvf_value_error, 'Parameter value must be nonpositive.')
   if (pool(id)%pos .and. any(v <= 0.0_dp)) &
      call raise_error(cvf_value_error, 'Parameter value must be positive.')
end if
pool(id)%data = v
end subroutine set_value2

recursive subroutine set_value1(e, v)
type(expr), intent(in) :: e
real(kind=dp), intent(in) :: v(:)
if (size(v) /= pool(e%id)%rows*pool(e%id)%cols) &
   call raise_error(cvf_value_error, 'set_value: invalid dimensions for '//pool(e%id)%name)
call set_value2(e, reshape(v, [pool(e%id)%rows, pool(e%id)%cols]))
end subroutine set_value1

recursive subroutine set_value0(e, v)
type(expr), intent(in) :: e
real(kind=dp), intent(in) :: v
call set_value1(e, [v])
end subroutine set_value0

!> store a value (or deallocate it when absent) without checks: used by the solver
recursive subroutine set_leaf_value_internal(id, v)
integer, intent(in) :: id
real(kind=dp), intent(in), optional :: v(:, :)
if (present(v)) then
   pool(id)%data = v
else
   if (allocated(pool(id)%data)) deallocate (pool(id)%data)
end if
end subroutine set_leaf_value_internal

!> numeric value (NaN where a variable or parameter has no value)
recursive function value(e) result(v)
type(expr), intent(in) :: e
real(kind=dp), allocatable :: v(:, :)
v = evaluate(e%id)
end function value

recursive function value_vec(e) result(v)
type(expr), intent(in) :: e
real(kind=dp), allocatable :: v(:)
v = vecf(evaluate(e%id))
end function value_vec

recursive real(kind=dp) function value_scalar(e) result(v)
type(expr), intent(in) :: e
real(kind=dp), allocatable :: a(:, :)
a = evaluate(e%id)
if (size(a) /= 1) call raise_error(cvf_value_error, 'value_scalar: expression is not scalar')
v = a(1, 1)
end function value_scalar

! ---- shape helpers ----

recursive integer function nrows(e)
type(expr), intent(in) :: e
nrows = pool(e%id)%rows
end function nrows

recursive integer function ncols(e)
type(expr), intent(in) :: e
ncols = pool(e%id)%cols
end function ncols

recursive integer function nsize(e)
type(expr), intent(in) :: e
nsize = pool(e%id)%rows*pool(e%id)%cols
end function nsize

recursive logical function is_scalar_id(id)
integer, intent(in) :: id
is_scalar_id = pool(id)%rows == 1 .and. pool(id)%cols == 1
end function is_scalar_id

recursive subroutine node_shape_check(cond, msg)
logical, intent(in) :: cond
character(len=*), intent(in) :: msg
if (.not. cond) call raise_error(cvf_value_error, msg)
end subroutine node_shape_check

!> number of entries of the (reduced) representation of a variable: n(n+1)/2 for symmetric
recursive integer function leaf_size(id)
integer, intent(in) :: id
if (has_dim_reducing_attr(id)) then
   leaf_size = pool(id)%rows*(pool(id)%rows + 1)/2
else
   leaf_size = pool(id)%rows*pool(id)%cols
end if
end function leaf_size

!> symmetric, psd and nsd variables are represented by their upper triangle
recursive logical function has_dim_reducing_attr(id)
integer, intent(in) :: id
has_dim_reducing_attr = pool(id)%kind == k_variable .and. &
   (pool(id)%symmetric .or. pool(id)%psd .or. pool(id)%nsd)
end function has_dim_reducing_attr

!> append the leaves of the given kind under node id, depth first, left to right, without
!> duplicates (seen(i) marks nodes already listed); cvxpy's Expression.variables()
recursive subroutine collect_leaves(id, kind, list, n, seen)
integer, intent(in) :: id, kind
integer, allocatable, intent(inout) :: list(:)
integer, intent(inout) :: n
logical, intent(inout) :: seen(:)
integer :: i
integer, allocatable :: tmp(:)
if (pool(id)%kind == kind) then
   if (.not. seen(id)) then
      seen(id) = .true.
      if (.not. allocated(list)) allocate (list(16))
      if (n == size(list)) then
         allocate (tmp(2*n))
         tmp(1:n) = list(1:n)
         call move_alloc(tmp, list)
      end if
      n = n + 1
      list(n) = id
   end if
   return
end if
do i = 1, size(pool(id)%args)
   call collect_leaves(pool(id)%args(i), kind, list, n, seen)
end do
end subroutine collect_leaves

! ================================ DCP analysis ===========================================

!> no variables in the subtree (parameters are constants), cvxpy's is_constant; inside a DPP
!> scope (set_dpp_scope) parameters are not constant
recursive logical function is_constant_id(id) result(res)
integer, intent(in) :: id
res = const_core(id, dpp_on)
end function is_constant_id

recursive logical function const_core(id, dpp) result(res)
integer, intent(in) :: id
logical, intent(in) :: dpp
integer :: i, c
if (dpp) then
   c = pool(id)%c_const_d
else
   c = pool(id)%c_const
end if
if (c >= 0) then
   res = c == 1
   return
end if
select case (pool(id)%kind)
case (k_variable)
   res = .false.
case (k_parameter)
   res = .not. dpp
case (k_constant)
   res = .true.
case default
   res = .true.
   do i = 1, size(pool(id)%args)
      if (.not. const_core(pool(id)%args(i), dpp)) then
         res = .false.
         exit
      end if
   end do
end select
if (dpp) then
   pool(id)%c_const_d = merge(1, 0, res)
else
   pool(id)%c_const = merge(1, 0, res)
end if
end function const_core

!> the subtree contains parameters (cvxpy's expr.parameters() is not empty)
recursive logical function has_param_id(id) result(res)
integer, intent(in) :: id
integer :: i
if (pool(id)%c_param >= 0) then
   res = pool(id)%c_param == 1
   return
end if
res = pool(id)%kind == k_parameter
if (.not. res) then
   do i = 1, size(pool(id)%args)
      if (has_param_id(pool(id)%args(i))) then
         res = .true.
         exit
      end if
   end do
end if
pool(id)%c_param = merge(1, 0, res)
end function has_param_id

!> cvxpy's is_param_free: no parameters in the subtree
recursive logical function is_param_free_id(id)
integer, intent(in) :: id
is_param_free_id = .not. has_param_id(id)
end function is_param_free_id

!> cvxpy's is_param_affine: no variables, and affine with parameters treated as variables
recursive logical function is_param_affine_id(id)
integer, intent(in) :: id
logical :: prev
prev = dpp_on
dpp_on = .true.
is_param_affine_id = const_core(id, .false.) .and. is_affine_id(id)
dpp_on = prev
end function is_param_affine_id

!> enter (active = .true.) or leave cvxpy's DPP scope, in which parameters are treated as
!> affine non-constant leaves by the curvature analysis
recursive subroutine set_dpp_scope(active)
logical, intent(in) :: active
dpp_on = active
end subroutine set_dpp_scope

recursive logical function dpp_scope_active()
dpp_scope_active = dpp_on
end function dpp_scope_active

!> cvxpy's Expression.is_dpp('dcp'): DCP with the DPP rules
recursive logical function is_dpp_id(id)
integer, intent(in) :: id
logical :: prev
prev = dpp_on
dpp_on = .true.
is_dpp_id = is_dcp_id(id)
dpp_on = prev
end function is_dpp_id

recursive logical function is_affine_id(id)
integer, intent(in) :: id
is_affine_id = is_convex_id(id) .and. is_concave_id(id)
end function is_affine_id

recursive logical function is_dcp_id(id)
integer, intent(in) :: id
is_dcp_id = is_convex_id(id) .or. is_concave_id(id)
end function is_dcp_id

!> cvxpy's Atom.is_convex: constant, or a convex atom whose arguments follow the composition
!> rules (affine, or convex and increasing, or concave and decreasing)
recursive logical function is_convex_id(id) result(res)
integer, intent(in) :: id
integer :: i, a
if (dpp_on) then
   if (pool(id)%c_cvx_d >= 0) then
      res = pool(id)%c_cvx_d == 1
      return
   end if
else if (pool(id)%c_cvx >= 0) then
   res = pool(id)%c_cvx == 1
   return
end if
if (pool(id)%kind <= k_constant .or. is_constant_id(id)) then
   res = .true.
else
   res = atom_convex(id)
   if (res) then
      do i = 1, size(pool(id)%args)
         a = pool(id)%args(i)
         if (is_affine_id(a)) cycle
         if (is_convex_id(a) .and. is_incr_id(id, i)) cycle
         if (is_concave_id(a) .and. is_decr_id(id, i)) cycle
         res = .false.
         exit
      end do
   end if
end if
if (dpp_on) then
   pool(id)%c_cvx_d = merge(1, 0, res)
else
   pool(id)%c_cvx = merge(1, 0, res)
end if
end function is_convex_id

recursive logical function is_concave_id(id) result(res)
integer, intent(in) :: id
integer :: i, a
if (dpp_on) then
   if (pool(id)%c_ccv_d >= 0) then
      res = pool(id)%c_ccv_d == 1
      return
   end if
else if (pool(id)%c_ccv >= 0) then
   res = pool(id)%c_ccv == 1
   return
end if
if (pool(id)%kind <= k_constant .or. is_constant_id(id)) then
   res = .true.
else
   res = atom_concave(id)
   if (res) then
      do i = 1, size(pool(id)%args)
         a = pool(id)%args(i)
         if (is_affine_id(a)) cycle
         if (is_concave_id(a) .and. is_incr_id(id, i)) cycle
         if (is_convex_id(a) .and. is_decr_id(id, i)) cycle
         res = .false.
         exit
      end do
   end if
end if
if (dpp_on) then
   pool(id)%c_ccv_d = merge(1, 0, res)
else
   pool(id)%c_ccv = merge(1, 0, res)
end if
end function is_concave_id

!> is_atom_convex of the node
recursive logical function atom_convex(id) result(res)
integer, intent(in) :: id
integer :: k
k = pool(id)%kind
select case (k)
case (k_multiply, k_matmul, k_kron)
   res = product_affine(id)
case (k_conv)
   res = is_constant_id(pool(id)%args(1)) .or. is_constant_id(pool(id)%args(2))
case (k_div)
   res = is_constant_id(pool(id)%args(2))
case (k_quad_symbolic)
   res = .true.
case (k_first_atom:)
   res = .false.
   if (associated(atom_table(k - k_first_atom + 1)%atom_convex)) &
      res = atom_table(k - k_first_atom + 1)%atom_convex(id)
case default
   res = .true.
end select
end function atom_convex

recursive logical function atom_concave(id) result(res)
integer, intent(in) :: id
integer :: k
k = pool(id)%kind
select case (k)
case (k_multiply, k_matmul, k_kron)
   res = product_affine(id)
case (k_conv)
   res = is_constant_id(pool(id)%args(1)) .or. is_constant_id(pool(id)%args(2))
case (k_div)
   res = is_constant_id(pool(id)%args(2))
case (k_quad_symbolic)
   res = .false.
case (k_first_atom:)
   res = .false.
   if (associated(atom_table(k - k_first_atom + 1)%atom_concave)) &
      res = atom_table(k - k_first_atom + 1)%atom_concave(id)
case default
   res = .true.
end select
end function atom_concave

!> cvxpy's is_atom_convex of the node (used by the DQCP rules, cvf_dqcp)
recursive logical function is_atom_convex_id(id)
integer, intent(in) :: id
is_atom_convex_id = atom_convex(id)
end function is_atom_convex_id

!> cvxpy's is_atom_concave of the node
recursive logical function is_atom_concave_id(id)
integer, intent(in) :: id
is_atom_concave_id = atom_concave(id)
end function is_atom_concave_id

!> a product is affine if one factor is constant; in a DPP scope also if one factor is
!> parameter-affine and the other parameter-free (cvxpy's MulExpression.is_atom_convex)
recursive logical function product_affine(id) result(res)
integer, intent(in) :: id
integer :: a1, a2
a1 = pool(id)%args(1)
a2 = pool(id)%args(2)
res = is_constant_id(a1) .or. is_constant_id(a2)
if (res .or. .not. dpp_on) return
res = (is_param_affine_id(a1) .and. is_param_free_id(a2)) .or. &
   (is_param_affine_id(a2) .and. is_param_free_id(a1))
end function product_affine

!> is the node increasing in argument i
recursive logical function is_incr_id(id, i) result(res)
integer, intent(in) :: id, i
integer :: k
k = pool(id)%kind
select case (k)
case (k_neg)
   res = .false.
case (k_multiply, k_matmul, k_kron, k_conv)
   res = is_nonneg_id(pool(id)%args(3 - i))
case (k_div)
   if (i == 1) then
      res = is_nonneg_id(pool(id)%args(2))
   else
      res = is_nonpos_id(pool(id)%args(1))
   end if
case (k_linmap)
   res = all(pool(id)%sdata%nzval >= 0.0_dp)
case (k_quad_symbolic)
   res = .false.
case (k_first_atom:)
   res = .false.
   if (associated(atom_table(k - k_first_atom + 1)%incr)) &
      res = atom_table(k - k_first_atom + 1)%incr(id, i)
case default
   res = .true.
end select
end function is_incr_id

recursive logical function is_decr_id(id, i) result(res)
integer, intent(in) :: id, i
integer :: k
k = pool(id)%kind
select case (k)
case (k_neg)
   res = .true.
case (k_multiply, k_matmul, k_kron, k_conv)
   res = is_nonpos_id(pool(id)%args(3 - i))
case (k_div)
   if (i == 1) then
      res = is_nonpos_id(pool(id)%args(2))
   else
      res = is_nonneg_id(pool(id)%args(1))
   end if
case (k_linmap)
   res = all(pool(id)%sdata%nzval <= 0.0_dp)
case (k_first_atom:)
   res = .false.
   if (associated(atom_table(k - k_first_atom + 1)%decr)) &
      res = atom_table(k - k_first_atom + 1)%decr(id, i)
case default
   res = .false.
end select
end function is_decr_id

recursive logical function is_nonneg_id(id)
integer, intent(in) :: id
is_nonneg_id = iand(sign_of(id), sign_nonneg) /= 0
end function is_nonneg_id

recursive logical function is_nonpos_id(id)
integer, intent(in) :: id
is_nonpos_id = iand(sign_of(id), sign_nonpos) /= 0
end function is_nonpos_id

!> sign code of a node: sign_unknown, sign_nonneg, sign_nonpos or sign_zero (both)
recursive integer function sign_of(id) result(code)
integer, intent(in) :: id
logical :: nn, np, a_nn, a_np
integer :: i, k
real(kind=dp), allocatable :: d(:, :)
if (pool(id)%c_sign >= 0) then
   code = pool(id)%c_sign
   return
end if
k = pool(id)%kind
nn = .false.
np = .false.
select case (k)
case (k_variable)
   nn = pool(id)%nonneg .or. pool(id)%boolean
   np = pool(id)%nonpos
   if (allocated(pool(id)%lb)) nn = nn .or. all(pool(id)%lb >= 0.0_dp)
   if (allocated(pool(id)%ub)) np = np .or. all(pool(id)%ub <= 0.0_dp)
case (k_parameter)
   nn = pool(id)%nonneg
   np = pool(id)%nonpos
case (k_constant)
   if (pool(id)%sparse) then
      nn = all(pool(id)%sdata%nzval >= 0.0_dp)
      np = all(pool(id)%sdata%nzval <= 0.0_dp)
   else
      nn = all(pool(id)%data >= 0.0_dp)
      np = all(pool(id)%data <= 0.0_dp)
   end if
case (k_add, k_hstack, k_vstack)
   nn = .true.
   np = .true.
   do i = 1, size(pool(id)%args)
      nn = nn .and. is_nonneg_id(pool(id)%args(i))
      np = np .and. is_nonpos_id(pool(id)%args(i))
   end do
case (k_neg)
   nn = is_nonpos_id(pool(id)%args(1))
   np = is_nonneg_id(pool(id)%args(1))
case (k_multiply, k_matmul, k_kron, k_conv, k_div)
   call mul_sign(pool(id)%args(1), pool(id)%args(2), nn, np)
case (k_linmap)
   a_nn = is_nonneg_id(pool(id)%args(1))
   a_np = is_nonpos_id(pool(id)%args(1))
   d = reshape(pool(id)%sdata%nzval, [size(pool(id)%sdata%nzval), 1])
   if (a_nn .and. a_np) then
      nn = .true.
      np = .true.
   else
      nn = (a_nn .and. all(d >= 0.0_dp)) .or. (a_np .and. all(d <= 0.0_dp))
      np = (a_nn .and. all(d <= 0.0_dp)) .or. (a_np .and. all(d >= 0.0_dp))
   end if
case (k_quad_symbolic)
   nn = size(pool(id)%ipar) >= 3
   if (nn) nn = pool(id)%ipar(3) == 1
case (k_first_atom:)
   if (associated(atom_table(k - k_first_atom + 1)%sign)) &
      call atom_table(k - k_first_atom + 1)%sign(id, nn, np)
case default
   ! index, transpose, reshape, sum, trace, diag, upper_tri, cumsum, promote: sign of the arg
   nn = is_nonneg_id(pool(id)%args(1))
   np = is_nonpos_id(pool(id)%args(1))
end select
code = 0
if (nn) code = code + sign_nonneg
if (np) code = code + sign_nonpos
pool(id)%c_sign = code
end function sign_of

!> cvxpy's utilities.sign.mul_sign
recursive subroutine mul_sign(a, b, nn, np)
integer, intent(in) :: a, b
logical, intent(out) :: nn, np
logical :: lnn, lnp, rnn, rnp, lz, rz
lnn = is_nonneg_id(a)
lnp = is_nonpos_id(a)
rnn = is_nonneg_id(b)
rnp = is_nonpos_id(b)
lz = lnn .and. lnp
rz = rnn .and. rnp
nn = lz .or. rz .or. (lnn .and. rnn) .or. (lnp .and. rnp)
np = lz .or. rz .or. (lnn .and. rnp) .or. (lnp .and. rnn)
end subroutine mul_sign

!> cvxpy's is_quadratic
recursive logical function is_quadratic_id(id) result(res)
integer, intent(in) :: id
integer :: k, i, a1, a2
k = pool(id)%kind
if (k <= k_constant .or. is_constant_id(id)) then
   res = .true.
   return
end if
select case (k)
case (k_multiply, k_matmul, k_kron, k_conv)
   a1 = pool(id)%args(1)
   a2 = pool(id)%args(2)
   res = (is_constant_id(a1) .and. is_quadratic_id(a2)) .or. &
      (is_constant_id(a2) .and. is_quadratic_id(a1)) .or. &
      (is_affine_id(a1) .and. is_affine_id(a2))
case (k_div)
   res = is_quadratic_id(pool(id)%args(1)) .and. is_constant_id(pool(id)%args(2))
case (k_quad_symbolic)
   res = .true.
case (k_first_atom:)
   if (associated(atom_table(k - k_first_atom + 1)%quadratic)) then
      res = atom_table(k - k_first_atom + 1)%quadratic(id)
   else
      res = is_affine_id(id)
   end if
case default
   res = .true.
   do i = 1, size(pool(id)%args)
      if (.not. is_quadratic_id(pool(id)%args(i))) then
         res = .false.
         exit
      end if
   end do
end select
end function is_quadratic_id

!> cvxpy's has_quadratic_term: does the affine head contain a quadratic term
recursive logical function has_quadratic_term_id(id) result(res)
integer, intent(in) :: id
integer :: k, i
k = pool(id)%kind
res = .false.
select case (k)
case (k_variable, k_parameter, k_constant)
   res = .false.
case (k_div)
   res = has_quadratic_term_id(pool(id)%args(1)) .and. is_constant_id(pool(id)%args(2))
case (k_quad_symbolic)
   res = .true.
case (k_first_atom:)
   if (associated(atom_table(k - k_first_atom + 1)%quad_term)) &
      res = atom_table(k - k_first_atom + 1)%quad_term(id)
case default
   do i = 1, size(pool(id)%args)
      if (has_quadratic_term_id(pool(id)%args(i))) then
         res = .true.
         exit
      end if
   end do
end select
end function has_quadratic_term_id

!> symmetric constant or symmetric/psd/nsd variable (cvxpy's is_symmetric, conservative)
recursive logical function is_symmetric_id(id)
integer, intent(in) :: id
real(kind=dp), allocatable :: d(:, :)
is_symmetric_id = .false.
if (pool(id)%rows /= pool(id)%cols) return
select case (pool(id)%kind)
case (k_variable)
   is_symmetric_id = pool(id)%symmetric .or. pool(id)%psd .or. pool(id)%nsd
case (k_constant, k_parameter)
   d = constant_data(id)
   is_symmetric_id = all(abs(d - transpose(d)) <= 1.0e-10_dp*max(1.0_dp, maxval(abs(d))))
case default
   is_symmetric_id = pool(id)%rows == 1
end select
end function is_symmetric_id

!> positive semidefinite: a constant with eigenvalues >= -1e-10 (cvxpy's EIGVAL_TOL) or a
!> psd variable
recursive logical function is_psd_id(id)
integer, intent(in) :: id
is_psd_id = psd_check(id, 1.0_dp)
end function is_psd_id

recursive logical function is_nsd_id(id)
integer, intent(in) :: id
is_nsd_id = psd_check(id, -1.0_dp)
end function is_nsd_id

recursive logical function psd_check(id, s)
integer, intent(in) :: id
real(kind=dp), intent(in) :: s
real(kind=dp), allocatable :: d(:, :), w(:), v(:, :)
psd_check = .false.
if (pool(id)%rows /= pool(id)%cols) return
select case (pool(id)%kind)
case (k_variable)
   if (s > 0) then
      psd_check = pool(id)%psd
   else
      psd_check = pool(id)%nsd
   end if
case (k_constant, k_parameter)
   if (.not. is_symmetric_id(id)) return
   d = s*constant_data(id)
   if (any(is_nan(d))) return
   allocate (w(size(d, 1)), v(size(d, 1), size(d, 1)))
   call eigh(d, w, v)
   psd_check = minval(w) >= -1.0e-10_dp
case default
   if (pool(id)%rows == 1) then
      if (s > 0) then
         psd_check = is_nonneg_id(id)
      else
         psd_check = is_nonpos_id(id)
      end if
   end if
end select
end function psd_check

! ---- names ----

recursive function curvature_name(id) result(s)
integer, intent(in) :: id
character(len=:), allocatable :: s
if (is_constant_id(id)) then
   s = 'CONSTANT'
else if (is_affine_id(id)) then
   s = 'AFFINE'
else if (is_convex_id(id)) then
   s = 'CONVEX'
else if (is_concave_id(id)) then
   s = 'CONCAVE'
else
   s = 'UNKNOWN'
end if
end function curvature_name

recursive function sign_name(id) result(s)
integer, intent(in) :: id
character(len=:), allocatable :: s
select case (sign_of(id))
case (sign_zero)
   s = 'ZERO'
case (sign_nonneg)
   s = 'NONNEGATIVE'
case (sign_nonpos)
   s = 'NONPOSITIVE'
case default
   s = 'UNKNOWN'
end select
end function sign_name

recursive function kind_name(kind) result(s)
integer, intent(in) :: kind
character(len=:), allocatable :: s
select case (kind)
case (k_variable)
   s = 'variable'
case (k_parameter)
   s = 'parameter'
case (k_constant)
   s = 'constant'
case (k_add)
   s = 'add'
case (k_neg)
   s = 'neg'
case (k_multiply)
   s = 'multiply'
case (k_matmul)
   s = 'matmul'
case (k_div)
   s = 'div'
case (k_index)
   s = 'index'
case (k_transpose)
   s = 'transpose'
case (k_reshape)
   s = 'reshape'
case (k_sum)
   s = 'sum'
case (k_hstack)
   s = 'hstack'
case (k_vstack)
   s = 'vstack'
case (k_trace)
   s = 'trace'
case (k_diag_vec)
   s = 'diag_vec'
case (k_diag_mat)
   s = 'diag_mat'
case (k_upper_tri)
   s = 'upper_tri'
case (k_kron)
   s = 'kron'
case (k_conv)
   s = 'conv'
case (k_cumsum)
   s = 'cumsum'
case (k_promote)
   s = 'promote'
case (k_linmap)
   s = 'linmap'
case (k_quad_symbolic)
   s = 'symbolic_quad_form'
case (k_first_atom:)
   s = trim(atom_table(kind - k_first_atom + 1)%name)
case default
   s = 'unknown'
end select
end function kind_name

! ================================ numeric evaluation =====================================

!> value of a node (cvxpy's Expression.value), NaN where a leaf has no value
recursive function evaluate(id) result(v)
integer, intent(in) :: id
real(kind=dp), allocatable :: v(:, :)
type(dense_array), allocatable :: av(:)
real(kind=dp), allocatable :: x(:), y(:), c(:, :)
integer :: k, i, j, m, n, na, p, q, off, kk
k = pool(id)%kind
m = pool(id)%rows
n = pool(id)%cols
select case (k)
case (k_variable, k_parameter)
   if (allocated(pool(id)%data)) then
      v = pool(id)%data
   else
      allocate (v(m, n))
      v = nan()
   end if
   return
case (k_constant)
   v = constant_data(id)
   return
end select
na = size(pool(id)%args)
allocate (av(na))
do i = 1, na
   av(i)%a = evaluate(pool(id)%args(i))
end do
allocate (v(m, n))
v = 0.0_dp
select case (k)
case (k_add)
   do i = 1, na
      if (size(av(i)%a) == 1 .and. m*n /= 1) then
         v = v + av(i)%a(1, 1)
      else
         v = v + av(i)%a
      end if
   end do
case (k_neg)
   v = -av(1)%a
case (k_multiply, k_div)
   if (size(av(1)%a) == 1) then
      av(1)%a = spread_scalar(av(1)%a(1, 1), m, n)
   end if
   if (size(av(2)%a) == 1) then
      av(2)%a = spread_scalar(av(2)%a(1, 1), m, n)
   end if
   if (k == k_multiply) then
      v = av(1)%a*av(2)%a
   else
      v = av(1)%a/av(2)%a
   end if
case (k_matmul)
   if (size(av(1)%a) == 1 .and. size(av(2)%a) /= 1) then
      v = av(1)%a(1, 1)*av(2)%a
   else if (size(av(2)%a) == 1 .and. size(av(1)%a) /= 1) then
      v = av(1)%a*av(2)%a(1, 1)
   else if (size(av(1)%a, 2) == size(av(2)%a, 1)) then
      v = matmul(av(1)%a, av(2)%a)
   else
      ! inner product of two vectors (numpy's 1-d semantics)
      v(1, 1) = sum(av(1)%a*av(2)%a)
   end if
case (k_index)
   x = vecf(av(1)%a)
   v = reshape(x(pool(id)%ipar), [m, n])
case (k_transpose)
   v = transpose(av(1)%a)
case (k_reshape)
   v = reshape(av(1)%a, [m, n])
case (k_sum)
   select case (pool(id)%ipar(1))
   case (0)
      v(1, 1) = sum(av(1)%a)
   case (1)
      v = reshape(sum(av(1)%a, dim=1), [m, n])
   case default
      v = reshape(sum(av(1)%a, dim=2), [m, n])
   end select
case (k_hstack, k_vstack)
   if (k == k_hstack) then
      off = 0
      do i = 1, na
         v(:, off + 1:off + size(av(i)%a, 2)) = av(i)%a
         off = off + size(av(i)%a, 2)
      end do
   else
      off = 0
      do i = 1, na
         v(off + 1:off + size(av(i)%a, 1), :) = av(i)%a
         off = off + size(av(i)%a, 1)
      end do
   end if
case (k_trace)
   v(1, 1) = sum([(av(1)%a(i, i), i=1, size(av(1)%a, 1))])
case (k_diag_vec)
   x = vecf(av(1)%a)
   kk = pool(id)%ipar(1)
   do i = 1, size(x)
      if (kk >= 0) then
         v(i, i + kk) = x(i)
      else
         v(i - kk, i) = x(i)
      end if
   end do
case (k_diag_mat)
   kk = pool(id)%ipar(1)
   do i = 1, m
      if (kk >= 0) then
         v(i, 1) = av(1)%a(i, i + kk)
      else
         v(i, 1) = av(1)%a(i - kk, i)
      end if
   end do
case (k_upper_tri)
   p = 0
   do i = 1, size(av(1)%a, 1)
      do j = i + 1, size(av(1)%a, 2)
         p = p + 1
         v(p, 1) = av(1)%a(i, j)
      end do
   end do
case (k_kron)
   p = size(av(1)%a, 1)
   q = size(av(1)%a, 2)
   do j = 1, q
      do i = 1, p
         v((i - 1)*size(av(2)%a, 1) + 1:i*size(av(2)%a, 1), &
            (j - 1)*size(av(2)%a, 2) + 1:j*size(av(2)%a, 2)) = av(1)%a(i, j)*av(2)%a
      end do
   end do
case (k_conv)
   x = vecf(av(1)%a)
   y = vecf(av(2)%a)
   c = reshape(v, [m*n, 1])
   do i = 1, size(x)
      do j = 1, size(y)
         c(i + j - 1, 1) = c(i + j - 1, 1) + x(i)*y(j)
      end do
   end do
   v = reshape(c, [m, n])
case (k_cumsum)
   v = av(1)%a
   if (pool(id)%ipar(1) == 1) then
      do i = 2, m
         v(i, :) = v(i, :) + v(i - 1, :)
      end do
   else
      do j = 2, n
         v(:, j) = v(:, j) + v(:, j - 1)
      end do
   end if
case (k_promote)
   v = av(1)%a(1, 1)
case (k_linmap)
   x = vecf(av(1)%a)
   c = csc_to_dense(pool(id)%sdata)
   v = reshape(matmul(c, x), [m, n])
case (k_quad_symbolic)
   x = vecf(av(1)%a)
   c = csc_to_dense(pool(id)%sdata)
   if (pool(id)%ipar(1) == 0) then
      v(1, 1) = dot_product(x, matmul(c, x))
   else
      v = reshape([(c(i, i)*x(i)**2, i=1, size(x))], [m, n])
   end if
case (k_first_atom:)
   v = atom_table(k - k_first_atom + 1)%numeric(id, av)
case default
   call raise_error(cvf_type_error, 'evaluate: unknown node kind')
end select
end function evaluate

recursive pure function spread_scalar(x, m, n) result(a)
real(kind=dp), intent(in) :: x
integer, intent(in) :: m, n
real(kind=dp), allocatable :: a(:, :)
allocate (a(m, n))
a = x
end function spread_scalar

! ================================ type-bound wrappers ====================================

recursive function tb_value(self) result(v)
class(expr), intent(in) :: self
real(kind=dp), allocatable :: v(:, :)
v = evaluate(self%id)
end function tb_value

recursive function tb_value_vec(self) result(v)
class(expr), intent(in) :: self
real(kind=dp), allocatable :: v(:)
v = vecf(evaluate(self%id))
end function tb_value_vec

recursive real(kind=dp) function tb_value_scalar(self) result(v)
class(expr), intent(in) :: self
v = value_scalar(expr(self%id))
end function tb_value_scalar

recursive subroutine tb_set_value0(self, v)
class(expr), intent(in) :: self
real(kind=dp), intent(in) :: v
call set_value0(expr(self%id), v)
end subroutine tb_set_value0

recursive subroutine tb_set_value1(self, v)
class(expr), intent(in) :: self
real(kind=dp), intent(in) :: v(:)
call set_value1(expr(self%id), v)
end subroutine tb_set_value1

recursive subroutine tb_set_value2(self, v)
class(expr), intent(in) :: self
real(kind=dp), intent(in) :: v(:, :)
call set_value2(expr(self%id), v)
end subroutine tb_set_value2

recursive integer function tb_rows(self)
class(expr), intent(in) :: self
tb_rows = pool(self%id)%rows
end function tb_rows

recursive integer function tb_cols(self)
class(expr), intent(in) :: self
tb_cols = pool(self%id)%cols
end function tb_cols

recursive integer function tb_size(self)
class(expr), intent(in) :: self
tb_size = pool(self%id)%rows*pool(self%id)%cols
end function tb_size

recursive logical function tb_is_scalar(self)
class(expr), intent(in) :: self
tb_is_scalar = is_scalar_id(self%id)
end function tb_is_scalar

recursive logical function tb_is_constant(self)
class(expr), intent(in) :: self
tb_is_constant = is_constant_id(self%id)
end function tb_is_constant

recursive logical function tb_is_affine(self)
class(expr), intent(in) :: self
tb_is_affine = is_affine_id(self%id)
end function tb_is_affine

recursive logical function tb_is_convex(self)
class(expr), intent(in) :: self
tb_is_convex = is_convex_id(self%id)
end function tb_is_convex

recursive logical function tb_is_concave(self)
class(expr), intent(in) :: self
tb_is_concave = is_concave_id(self%id)
end function tb_is_concave

recursive logical function tb_is_dcp(self)
class(expr), intent(in) :: self
tb_is_dcp = is_dcp_id(self%id)
end function tb_is_dcp

recursive logical function tb_is_dpp(self)
class(expr), intent(in) :: self
tb_is_dpp = is_dpp_id(self%id)
end function tb_is_dpp

recursive logical function tb_is_quadratic(self)
class(expr), intent(in) :: self
tb_is_quadratic = is_quadratic_id(self%id)
end function tb_is_quadratic

recursive logical function tb_is_nonneg(self)
class(expr), intent(in) :: self
tb_is_nonneg = is_nonneg_id(self%id)
end function tb_is_nonneg

recursive logical function tb_is_nonpos(self)
class(expr), intent(in) :: self
tb_is_nonpos = is_nonpos_id(self%id)
end function tb_is_nonpos

recursive function tb_curvature(self) result(s)
class(expr), intent(in) :: self
character(len=:), allocatable :: s
s = curvature_name(self%id)
end function tb_curvature

recursive function tb_sign(self) result(s)
class(expr), intent(in) :: self
character(len=:), allocatable :: s
s = sign_name(self%id)
end function tb_sign

recursive function tb_name(self) result(s)
class(expr), intent(in) :: self
character(len=:), allocatable :: s
if (allocated(pool(self%id)%name)) then
   s = pool(self%id)%name
else
   s = kind_name(pool(self%id)%kind)
end if
end function tb_name

end module cvf_expression
