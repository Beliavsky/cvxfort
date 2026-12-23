!> Constraints: equality and inequality relations (==, <=, >=), the cones Zero, NonNeg, NonPos,
!> SOC, PSD, ExpCone and PowCone3D, their DCP checks and dual values.  Translated from cvxpy
!> constraints/{constraint,zero,nonpos,second_order,psd,exponential,power}.py.
!>
!> A constraint is a handle, type(constraint), to an entry of a module-level pool, like
!> expressions.  Relational operators follow Python's operator reflection, so that the data
!> match cvxpy: a == b gives Equality(a, b) (and c == x, c constant, gives Equality(x, c));
!> a <= b and b >= a give Inequality(a, b), lowered to NonNeg(b - a).
module cvf_constraint
use cvf_kinds, only: dp, nan, raise_error, cvf_value_error
use cvf_expression
use cvf_atoms_affine, only: operator(-)
implicit none
private

integer, parameter, public :: c_zero = 1        !< Zero(x): x == 0
integer, parameter, public :: c_nonneg = 2      !< NonNeg(x): x >= 0
integer, parameter, public :: c_nonpos = 3      !< NonPos(x): x <= 0
integer, parameter, public :: c_equality = 4    !< Equality(a, b): a == b
integer, parameter, public :: c_inequality = 5  !< Inequality(a, b): a <= b
integer, parameter, public :: c_soc = 6         !< SOC(t, X, axis): ||X(:,j)|| <= t(j)
integer, parameter, public :: c_psd = 7         !< PSD(X): (X + X')/2 positive semidefinite
integer, parameter, public :: c_exp = 8         !< ExpCone(x, y, z): y exp(x/y) <= z
integer, parameter, public :: c_pow3d = 9       !< PowCone3D(x, y, z, alpha)
integer, parameter, public :: c_svec_psd = 10   !< SvecPSD (internal: scaled upper triangle)

!> a constraint of the pool
type, public :: con_node
   integer :: kind = 0
   integer, allocatable :: args(:)            !< expression ids
   integer :: axis = 0                        !< SOC: 0 cones are columns, 1 rows
   real(kind=dp), allocatable :: alpha(:)     !< PowCone3D exponents, one per cone
   integer :: uid = 0                         !< unique id
   integer :: rows = 1, cols = 1              !< shape of the dual value (see dual_value)
   real(kind=dp), allocatable :: dual(:)      !< dual value, column-major in that shape
   integer :: psd_n = 0                       !< SvecPSD: order of the matrix
end type con_node

!> handle of a constraint
type, public :: constraint
   integer :: id = 0
contains
   procedure :: dual_value => tb_dual_value
   procedure :: dual_vec => tb_dual_vec
   procedure :: dual_scalar => tb_dual_scalar
   procedure :: is_dcp => tb_is_dcp
   procedure :: size => tb_size
end type constraint

type(con_node), allocatable, public, protected :: cpool(:)
integer, public, protected :: ncpool = 0
integer, save :: next_uid = 0

public :: operator(==), operator(<=), operator(>=), zero, nonneg, nonpos, soc, psd, nsd, &
   expcone, powcone3d, equality, inequality, new_constraint, con_is_dcp, con_size, &
   dual_value, set_dual_internal, num_cones, cone_size_soc, reset_constraints

interface operator(==)
   module procedure eq_ee, eq_er0, eq_r0e, eq_er1, eq_r1e, eq_er2, eq_r2e, eq_ei0, eq_i0e
end interface
interface operator(<=)
   module procedure le_ee, le_er0, le_r0e, le_er1, le_r1e, le_er2, le_r2e, le_ei0, le_i0e
end interface
interface operator(>=)
   module procedure ge_ee, ge_er0, ge_r0e, ge_er1, ge_r1e, ge_er2, ge_r2e, ge_ei0, ge_i0e
end interface
interface psd
   module procedure psd_1, psd_2
end interface
interface nsd
   module procedure nsd_1, nsd_2
end interface
interface powcone3d
   module procedure powcone3d_r0, powcone3d_r1
end interface

contains

recursive subroutine ensure_ccapacity(n)
integer, intent(in) :: n
type(con_node), allocatable :: tmp(:)
if (.not. allocated(cpool)) allocate (cpool(max(256, n)))
if (size(cpool) >= n) return
allocate (tmp(max(2*size(cpool), n)))
tmp(1:ncpool) = cpool(1:ncpool)
call move_alloc(tmp, cpool)
end subroutine ensure_ccapacity

!> create a constraint of the given kind on the expressions args; the dual value has shape
!> (rows x cols).  The inputs are copied before the pool may grow (callers pass components
!> of cpool, e.g. cpool(cid)%rows, which a reallocation would free)
recursive type(constraint) function new_constraint(kind, args, rows, cols, axis, alpha) result(c)
integer, intent(in) :: kind
integer, intent(in) :: args(:)
integer, intent(in) :: rows, cols
integer, intent(in), optional :: axis
real(kind=dp), intent(in), optional :: alpha(:)
integer :: id, k, m, n, ax
integer, allocatable :: a(:)
real(kind=dp), allocatable :: al(:)
k = kind
a = args
m = rows
n = cols
ax = 0
if (present(axis)) ax = axis
if (present(alpha)) al = alpha
call ensure_ccapacity(ncpool + 1)
ncpool = ncpool + 1
id = ncpool
cpool(id) = con_node()
cpool(id)%kind = k
cpool(id)%args = a
cpool(id)%rows = m
cpool(id)%cols = n
cpool(id)%axis = ax
if (allocated(al)) cpool(id)%alpha = al
next_uid = next_uid + 1
cpool(id)%uid = next_uid
c%id = id
end function new_constraint

!> forget all constraints (handles become invalid)
recursive subroutine reset_constraints()
ncpool = 0
end subroutine reset_constraints

! ================================ constructors ===========================================

recursive subroutine bshape(a, b, m, n)
type(expr), intent(in) :: a, b
integer, intent(out) :: m, n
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
   call raise_error(cvf_value_error, 'constraint: incompatible dimensions')
end if
end subroutine bshape

!> lhs == rhs
recursive type(constraint) function equality(lhs, rhs) result(c)
type(expr), intent(in) :: lhs, rhs
integer :: m, n
call bshape(lhs, rhs, m, n)
c = new_constraint(c_equality, [lhs%id, rhs%id], m, n)
end function equality

!> lhs <= rhs
recursive type(constraint) function inequality(lhs, rhs) result(c)
type(expr), intent(in) :: lhs, rhs
integer :: m, n
call bshape(lhs, rhs, m, n)
c = new_constraint(c_inequality, [lhs%id, rhs%id], m, n)
end function inequality

!> x == 0
recursive type(constraint) function zero(x) result(c)
type(expr), intent(in) :: x
c = new_constraint(c_zero, [x%id], nrows(x), ncols(x))
end function zero

!> x >= 0
recursive type(constraint) function nonneg(x) result(c)
type(expr), intent(in) :: x
c = new_constraint(c_nonneg, [x%id], nrows(x), ncols(x))
end function nonneg

!> x <= 0
recursive type(constraint) function nonpos(x) result(c)
type(expr), intent(in) :: x
c = new_constraint(c_nonpos, [x%id], nrows(x), ncols(x))
end function nonpos

!> second-order cone ||X(:, j)||_2 <= t(j) (axis = 0, the default), or for the rows of X
!> (axis = 1); t is a scalar or a vector with one entry per cone.  The dual value has shape
!> (cone size x number of cones): column j is (dual of t(j), dual of the j-th cone of X).
recursive type(constraint) function soc(t, x, axis) result(c)
type(expr), intent(in) :: t, x
integer, intent(in), optional :: axis
integer :: ax, ncones, csize
ax = 0
if (present(axis)) ax = axis
if (ax == 0) then
   ncones = ncols(x)
   csize = nrows(x) + 1
else
   ncones = nrows(x)
   csize = ncols(x) + 1
end if
if (nsize(t) /= ncones) &
   call raise_error(cvf_value_error, 'soc: t must have one entry per cone')
c = new_constraint(c_soc, [t%id, x%id], csize, ncones, axis=ax)
end function soc

!> x is positive semidefinite (cvxpy's x >> 0); x must be square
recursive type(constraint) function psd_1(x) result(c)
type(expr), intent(in) :: x
if (nrows(x) /= ncols(x)) call raise_error(cvf_value_error, 'psd: argument must be square')
c = new_constraint(c_psd, [x%id], nrows(x), ncols(x))
end function psd_1

!> a - b is positive semidefinite (cvxpy's a >> b)
recursive type(constraint) function psd_2(a, b) result(c)
type(expr), intent(in) :: a, b
c = psd_1(a - b)
end function psd_2

!> x is negative semidefinite (cvxpy's x << 0, PSD(0 - x))
recursive type(constraint) function nsd_1(x) result(c)
type(expr), intent(in) :: x
c = psd_1(constant(0.0_dp) - x)
end function nsd_1

!> a << b: b - a is positive semidefinite
recursive type(constraint) function nsd_2(a, b) result(c)
type(expr), intent(in) :: a, b
c = psd_1(b - a)
end function nsd_2

!> exponential cone, elementwise: y exp(x/y) <= z, y > 0 (closure).  The dual value has
!> shape (3 x number of cones): row k holds the duals of the k-th argument.
recursive type(constraint) function expcone(x, y, z) result(c)
type(expr), intent(in) :: x, y, z
if (nsize(x) /= nsize(y) .or. nsize(x) /= nsize(z)) &
   call raise_error(cvf_value_error, 'expcone: arguments must have the same size')
c = new_constraint(c_exp, [x%id, y%id, z%id], 3, nsize(x))
end function expcone

!> 3-d power cone, elementwise: x^alpha y^(1-alpha) >= |z|, x, y >= 0.  Dual value as for
!> expcone.
recursive type(constraint) function powcone3d_r0(x, y, z, alpha) result(c)
type(expr), intent(in) :: x, y, z
real(kind=dp), intent(in) :: alpha
real(kind=dp), allocatable :: a(:)
allocate (a(nsize(x)))
a = alpha
c = powcone3d_r1(x, y, z, a)
end function powcone3d_r0

recursive type(constraint) function powcone3d_r1(x, y, z, alpha) result(c)
type(expr), intent(in) :: x, y, z
real(kind=dp), intent(in) :: alpha(:)
if (nsize(x) /= nsize(y) .or. nsize(x) /= nsize(z)) &
   call raise_error(cvf_value_error, 'powcone3d: arguments must have the same size')
if (size(alpha) /= nsize(x)) &
   call raise_error(cvf_value_error, 'powcone3d: alpha must have one entry per cone')
if (any(alpha <= 0.0_dp) .or. any(alpha >= 1.0_dp)) &
   call raise_error(cvf_value_error, 'powcone3d: alpha must be in (0, 1)')
c = new_constraint(c_pow3d, [x%id, y%id, z%id], 3, nsize(x), alpha=alpha)
end function powcone3d_r1

! ================================ properties =============================================

!> cvxpy's Constraint.is_dcp
recursive logical function con_is_dcp(c)
type(constraint), intent(in) :: c
integer :: i
integer, allocatable :: a(:)
a = cpool(c%id)%args
select case (cpool(c%id)%kind)
case (c_zero, c_equality)
   con_is_dcp = all([(is_affine_id(a(i)), i=1, size(a))])
case (c_nonneg)
   con_is_dcp = is_concave_id(a(1))
case (c_nonpos)
   con_is_dcp = is_convex_id(a(1))
case (c_inequality)
   con_is_dcp = is_convex_id(a(1)) .and. is_concave_id(a(2))
case default
   con_is_dcp = all([(is_affine_id(a(i)), i=1, size(a))])
end select
end function con_is_dcp

!> number of scalar constraints
recursive integer function con_size(c)
type(constraint), intent(in) :: c
con_size = cpool(c%id)%rows*cpool(c%id)%cols
end function con_size

recursive integer function num_cones(id)
integer, intent(in) :: id
num_cones = cpool(id)%cols
end function num_cones

recursive integer function cone_size_soc(id)
integer, intent(in) :: id
cone_size_soc = cpool(id)%rows
end function cone_size_soc

!> store the dual value (column-major in the constraint's dual shape) or clear it
recursive subroutine set_dual_internal(id, d)
integer, intent(in) :: id
real(kind=dp), intent(in), optional :: d(:)
if (present(d)) then
   cpool(id)%dual = d
else
   if (allocated(cpool(id)%dual)) deallocate (cpool(id)%dual)
end if
end subroutine set_dual_internal

!> the dual value (NaN before a solve): the shape of the constraint for Zero, NonNeg, NonPos,
!> Equality, Inequality and PSD; (cone size x cones) for SOC; (3 x cones) for the exponential
!> and power cones
recursive function dual_value(c) result(d)
type(constraint), intent(in) :: c
real(kind=dp), allocatable :: d(:, :)
integer :: m, n
m = cpool(c%id)%rows
n = cpool(c%id)%cols
if (allocated(cpool(c%id)%dual)) then
   d = reshape(cpool(c%id)%dual, [m, n])
else
   allocate (d(m, n))
   d = nan()
end if
end function dual_value

recursive function tb_dual_value(self) result(d)
class(constraint), intent(in) :: self
real(kind=dp), allocatable :: d(:, :)
d = dual_value(constraint(self%id))
end function tb_dual_value

recursive function tb_dual_vec(self) result(d)
class(constraint), intent(in) :: self
real(kind=dp), allocatable :: d(:)
d = vecf(dual_value(constraint(self%id)))
end function tb_dual_vec

recursive real(kind=dp) function tb_dual_scalar(self) result(d)
class(constraint), intent(in) :: self
real(kind=dp), allocatable :: a(:, :)
a = dual_value(constraint(self%id))
d = a(1, 1)
end function tb_dual_scalar

recursive logical function tb_is_dcp(self)
class(constraint), intent(in) :: self
tb_is_dcp = con_is_dcp(constraint(self%id))
end function tb_is_dcp

recursive integer function tb_size(self)
class(constraint), intent(in) :: self
tb_size = con_size(constraint(self%id))
end function tb_size

! ================================ relational operators ===================================

recursive type(constraint) function eq_ee(a, b) result(c)
type(expr), intent(in) :: a, b
c = equality(a, b)
end function eq_ee

recursive type(constraint) function eq_er0(a, b) result(c)
type(expr), intent(in) :: a
real(kind=dp), intent(in) :: b
c = equality(a, constant(b))
end function eq_er0

!> c == x is evaluated by Python as x == c
recursive type(constraint) function eq_r0e(a, b) result(c)
real(kind=dp), intent(in) :: a
type(expr), intent(in) :: b
c = equality(b, constant(a))
end function eq_r0e

recursive type(constraint) function eq_er1(a, b) result(c)
type(expr), intent(in) :: a
real(kind=dp), intent(in) :: b(:)
c = equality(a, constant(b))
end function eq_er1

recursive type(constraint) function eq_r1e(a, b) result(c)
real(kind=dp), intent(in) :: a(:)
type(expr), intent(in) :: b
c = equality(b, constant(a))
end function eq_r1e

recursive type(constraint) function eq_er2(a, b) result(c)
type(expr), intent(in) :: a
real(kind=dp), intent(in) :: b(:, :)
c = equality(a, constant(b))
end function eq_er2

recursive type(constraint) function eq_r2e(a, b) result(c)
real(kind=dp), intent(in) :: a(:, :)
type(expr), intent(in) :: b
c = equality(b, constant(a))
end function eq_r2e

recursive type(constraint) function eq_ei0(a, b) result(c)
type(expr), intent(in) :: a
integer, intent(in) :: b
c = equality(a, constant(real(b, dp)))
end function eq_ei0

recursive type(constraint) function eq_i0e(a, b) result(c)
integer, intent(in) :: a
type(expr), intent(in) :: b
c = equality(b, constant(real(a, dp)))
end function eq_i0e

recursive type(constraint) function le_ee(a, b) result(c)
type(expr), intent(in) :: a, b
c = inequality(a, b)
end function le_ee

recursive type(constraint) function le_er0(a, b) result(c)
type(expr), intent(in) :: a
real(kind=dp), intent(in) :: b
c = inequality(a, constant(b))
end function le_er0

recursive type(constraint) function le_r0e(a, b) result(c)
real(kind=dp), intent(in) :: a
type(expr), intent(in) :: b
c = inequality(constant(a), b)
end function le_r0e

recursive type(constraint) function le_er1(a, b) result(c)
type(expr), intent(in) :: a
real(kind=dp), intent(in) :: b(:)
c = inequality(a, constant(b))
end function le_er1

recursive type(constraint) function le_r1e(a, b) result(c)
real(kind=dp), intent(in) :: a(:)
type(expr), intent(in) :: b
c = inequality(constant(a), b)
end function le_r1e

recursive type(constraint) function le_er2(a, b) result(c)
type(expr), intent(in) :: a
real(kind=dp), intent(in) :: b(:, :)
c = inequality(a, constant(b))
end function le_er2

recursive type(constraint) function le_r2e(a, b) result(c)
real(kind=dp), intent(in) :: a(:, :)
type(expr), intent(in) :: b
c = inequality(constant(a), b)
end function le_r2e

recursive type(constraint) function le_ei0(a, b) result(c)
type(expr), intent(in) :: a
integer, intent(in) :: b
c = inequality(a, constant(real(b, dp)))
end function le_ei0

recursive type(constraint) function le_i0e(a, b) result(c)
integer, intent(in) :: a
type(expr), intent(in) :: b
c = inequality(constant(real(a, dp)), b)
end function le_i0e

recursive type(constraint) function ge_ee(a, b) result(c)
type(expr), intent(in) :: a, b
c = inequality(b, a)
end function ge_ee

recursive type(constraint) function ge_er0(a, b) result(c)
type(expr), intent(in) :: a
real(kind=dp), intent(in) :: b
c = inequality(constant(b), a)
end function ge_er0

recursive type(constraint) function ge_r0e(a, b) result(c)
real(kind=dp), intent(in) :: a
type(expr), intent(in) :: b
c = inequality(b, constant(a))
end function ge_r0e

recursive type(constraint) function ge_er1(a, b) result(c)
type(expr), intent(in) :: a
real(kind=dp), intent(in) :: b(:)
c = inequality(constant(b), a)
end function ge_er1

recursive type(constraint) function ge_r1e(a, b) result(c)
real(kind=dp), intent(in) :: a(:)
type(expr), intent(in) :: b
c = inequality(b, constant(a))
end function ge_r1e

recursive type(constraint) function ge_er2(a, b) result(c)
type(expr), intent(in) :: a
real(kind=dp), intent(in) :: b(:, :)
c = inequality(constant(b), a)
end function ge_er2

recursive type(constraint) function ge_r2e(a, b) result(c)
real(kind=dp), intent(in) :: a(:, :)
type(expr), intent(in) :: b
c = inequality(b, constant(a))
end function ge_r2e

recursive type(constraint) function ge_ei0(a, b) result(c)
type(expr), intent(in) :: a
integer, intent(in) :: b
c = inequality(constant(real(b, dp)), a)
end function ge_ei0

recursive type(constraint) function ge_i0e(a, b) result(c)
integer, intent(in) :: a
type(expr), intent(in) :: b
c = inequality(b, constant(real(a, dp)))
end function ge_i0e

end module cvf_constraint
