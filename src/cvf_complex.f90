!> Complex expressions: complex variables, parameters and constants, the affine atoms on
!> complex data (real, imag, conj, transpose and conjugate transpose, arithmetic, matmul,
!> sum, indexing, stacking, trace, diag, kron, ...), the atoms of complex arguments (abs,
!> norms, sum_squares, quad_over_lin, quad_form with a Hermitian matrix), complex
!> constraints (equality, zero, Hermitian PSD, second-order cone) and the recovery of complex
!> values and duals.  Translated from cvxpy reductions/complex2real/complex2real.py and
!> canonicalizers/*.py, atoms/affine/{real,imag,conj,wraps}.py and the complex parts of
!> expressions/{expression,leaf,variable}.py and constants/{constant,parameter}.py.
!>
!> Design: cvxpy keeps complex expression trees and lowers them to real ones in its
!> Complex2Real reduction.  cvxfort lowers them when they are built: a complex expression,
!> type(cexpr), holds the real expressions of its real and imaginary parts (either may be
!> absent, cvxpy's None), and every operation on complex expressions applies cvxpy's
!> complex2real canonicalizer of that operation to the parts.  The parts are ordinary real
!> expressions and constraints of the core, so a problem with complex data is a real cvxfort
!> problem, built and solved as usual, whose stuffed data match cvxpy's (after Complex2Real)
!> in the same order.  The values of complex variables and the duals of complex constraints
!> are read from the parts after the solve (cvxpy's Complex2Real.invert):
!>
!>    type(cexpr) :: x
!>    type(cconstraint) :: c
!>    type(problem) :: prob
!>    x = cvariable(3)
!>    c = (cconstant(a) .mm. x) == cconstant(b)
!>    prob = problem(minimize(norm(x, 2.0_dp)), [c%cons])
!>    call prob%solve()
!>    print *, x%value(), c%dual_value()
!>
!> Leaves: a complex variable has a real and an imaginary real variable (<name>_real,
!> <name>_imag); an imaginary one (imag=.true.) only the latter; a Hermitian one a symmetric
!> real part and, for n > 1, a vector of the n(n-1)/2 entries of the strict upper triangle
!> (row by row) of its skew-symmetric imaginary part.  Complex parameters are split in the
!> same way into real parameters (cvxpy's stateful Complex2RealCanonMethods), so that DPP
!> problems keep their cached data; set their values with set_value(p, z).  Complex
!> constants keep both parts, or only the imaginary one when the real part is below 1e-5 and
!> the imaginary part is not (cvxpy's Constant.is_imag).
!>
!> Naming: operators (+ - * / .mm. ==) and the generic names of the core (sum, transpose,
!> reshape, matmul, index, kron, conv, abs, norm, norm2, quad_form, quad_over_lin, psd, nsd,
!> set_value; real, aimag, conjg) accept complex expressions; the other atoms have complex
!> versions prefixed with c (ctrace, cdiag, chstack, cvstack, csum_squares, cnorm1, ...);
!> the modulus is only the generic abs (cabs is an intrinsic).
!> ctranspose (and %H()) is the conjugate transpose, cvxpy's .H.
module cvf_complex
use cvf_kinds, only: dp, nan, raise_error, cvf_value_error, cvf_type_error, &
   cvf_not_implemented
use cvf_sparse, only: csc_matrix, csc_from_triplets, csc_identity
use cvf_expression
use cvf_atoms_affine
use cvf_atoms_quad, only: quad_form, quad_over_lin
use cvf_atoms_norm, only: norm, norm2, pnorm, norm1, norm_inf
use cvf_atoms_pwl, only: abs
use cvf_atoms_psd, only: lambda_max, lambda_sum_largest, sigma_max, norm_nuc, log_det, &
   von_neumann_entr, matrix_frac, sym_expr
use cvf_constraint
implicit none
private

!> handle of a complex expression: the ids of the real expressions of its real and imaginary
!> parts (0 when the part is absent, cvxpy's None)
type, public :: cexpr
   integer :: re = 0, im = 0
   integer :: rows = 1, cols = 1
   logical :: herm = .false.      !< known Hermitian (cvxpy's is_hermitian)
   integer :: leaf = 0            !< 0 not a leaf, 1 variable, 2 parameter, 3 constant
   integer :: re_leaf = 0         !< the real leaf of the real part (variables, parameters)
   integer :: im_leaf = 0         !< the real leaf of the imaginary part
   logical :: compact = .false.   !< im_leaf holds the strict upper triangle (Hermitian)
contains
   procedure :: value => tb_cvalue
   procedure :: value_vec => tb_cvalue_vec
   procedure :: is_real => tb_is_real
   procedure :: is_imag => tb_is_imag
   procedure :: is_complex => tb_is_complex
   procedure :: is_hermitian => tb_is_hermitian
   procedure :: is_affine => tb_is_affine
   procedure :: is_constant => tb_is_constant
   procedure :: real => tb_real
   procedure :: imag => tb_imag
   procedure :: conj => tb_conj
   procedure :: T => tb_transpose
   procedure :: H => tb_ctranspose
end type cexpr

integer, parameter, public :: cc_equality = 1  !< Equality(a, b) of complex expressions
integer, parameter, public :: cc_zero = 2      !< Zero(x)
integer, parameter, public :: cc_psd = 3       !< PSD(X), X Hermitian
integer, parameter, public :: cc_soc = 4       !< SOC(t, X), X complex

!> a complex constraint: the real constraints it is lowered to (cons, in cvxpy's order, to
!> be passed to problem) and how to recover its dual value
type, public :: cconstraint
   integer :: kind = 0
   integer :: re = 0, im = 0      !< constraint ids of the real and imaginary parts
   integer :: rows = 1, cols = 1  !< shape of the dual value
   type(constraint), allocatable :: cons(:)
contains
   procedure :: dual_value => tb_cdual_value
   procedure :: dual_vec => tb_cdual_vec
end type cconstraint

integer, parameter :: op_multiply = 1, op_matmul = 2, op_kron = 3, op_conv = 4, op_div = 5

public :: cvariable, cparameter, cconstant, as_cexpr, cplx, cvalue, cvalue_vec, cset_value, &
   is_real, is_imag, is_complex, is_hermitian, creal, cimag, conj, imag, cconj, cneg, cadd, &
   csub, cmultiply, cmatmul, cdivide, ctranspose, ctransp, csum, cindex, cslice, creshape, &
   cvec, chstack, cvstack, cbmat, ctrace, cdiag, cupper_tri, ckron, cconv, ccumsum, &
   cpromote, cnorm, cpnorm, cnorm1, cnorm_inf, cnorm2, csum_squares, cquad_over_lin, &
   cquad_form, hermitian_dilation, clambda_max, clambda_min, clambda_sum_largest, &
   clambda_sum_smallest, csigma_max, cnorm_nuc, clog_det, cvon_neumann_entr, cmatrix_frac, &
   cequality, czero, cpsd, cnsd, csoc, cdual_value, &
   cconstraint_of
public :: operator(+), operator(-), operator(*), operator(/), operator(.mm.), operator(==), &
   matmul, sum, transpose, reshape, index, kron, conv, abs, norm, norm2, quad_form, &
   quad_over_lin, psd, nsd, set_value, real, aimag, conjg, lambda_sum_largest

interface cconstant
   module procedure cconstant_z0, cconstant_z1, cconstant_z2, cconstant_r0, cconstant_r1, &
      cconstant_r2
end interface cconstant
interface cset_value
   module procedure cset_value0, cset_value1, cset_value2
end interface cset_value
interface set_value
   module procedure cset_value0, cset_value1, cset_value2
end interface set_value
interface real
   module procedure creal
end interface real
interface aimag
   module procedure cimag
end interface aimag
interface imag
   module procedure cimag
end interface imag
interface conjg
   module procedure cconj
end interface conjg
interface conj
   module procedure cconj
end interface conj
interface sum
   module procedure csum
end interface sum
interface transpose
   module procedure ctransp
end interface transpose
interface reshape
   module procedure creshape
end interface reshape
interface cindex
   module procedure cindex_1, cindex_2, cindex_v, cindex_vv
end interface cindex
interface index
   module procedure cindex_1, cindex_2, cindex_v, cindex_vv
end interface index
interface kron
   module procedure ckron
end interface kron
interface conv
   module procedure cconv
end interface conv
interface abs
   module procedure c_abs
end interface abs
interface norm
   module procedure cnorm
end interface norm
interface norm2
   module procedure cnorm2
end interface norm2
interface cquad_form
   module procedure cquad_form_z2, cquad_form_r2
end interface cquad_form
interface quad_form
   module procedure cquad_form_z2, cquad_form_r2
end interface quad_form
interface cquad_over_lin
   module procedure cquad_over_lin_ce, cquad_over_lin_cr0
end interface cquad_over_lin
interface quad_over_lin
   module procedure cquad_over_lin_ce, cquad_over_lin_cr0
end interface quad_over_lin
interface lambda_sum_largest
   module procedure clambda_sum_largest
end interface lambda_sum_largest
interface cpsd
   module procedure cpsd_1, cpsd_2
end interface cpsd
interface psd
   module procedure cpsd_1, cpsd_2
end interface psd
interface cnsd
   module procedure cnsd_1, cnsd_2
end interface cnsd
interface nsd
   module procedure cnsd_1, cnsd_2
end interface nsd
interface cdivide
   module procedure cdiv_cc, cdiv_ce, cdiv_cz0, cdiv_cr0, cdiv_cz2, cdiv_cr2, cdiv_ez0, &
      cdiv_ez2
end interface cdivide
interface operator(/)
   module procedure cdiv_cc, cdiv_ce, cdiv_cz0, cdiv_cr0, cdiv_cz2, cdiv_cr2, cdiv_ez0, &
      cdiv_ez2
end interface
interface operator(-)
   module procedure cneg
end interface
interface operator(+)
   module procedure cadd_cc, cadd_ce, cadd_ec, cadd_cz0, cadd_z0c, cadd_cz1, cadd_z1c, &
      cadd_cz2, cadd_z2c, cadd_cr0, cadd_r0c, cadd_cr1, cadd_r1c, cadd_cr2, cadd_r2c, &
      cadd_ez0, cadd_z0e, cadd_ez1, cadd_z1e, cadd_ez2, cadd_z2e
end interface
interface cadd
   module procedure cadd_cc, cadd_ce, cadd_ec, cadd_cz0, cadd_z0c, cadd_cz1, cadd_z1c, &
      cadd_cz2, cadd_z2c, cadd_cr0, cadd_r0c, cadd_cr1, cadd_r1c, cadd_cr2, cadd_r2c, &
      cadd_ez0, cadd_z0e, cadd_ez1, cadd_z1e, cadd_ez2, cadd_z2e
end interface cadd
interface operator(-)
   module procedure csub_cc, csub_ce, csub_ec, csub_cz0, csub_z0c, csub_cz1, csub_z1c, &
      csub_cz2, csub_z2c, csub_cr0, csub_r0c, csub_cr1, csub_r1c, csub_cr2, csub_r2c, &
      csub_ez0, csub_z0e, csub_ez1, csub_z1e, csub_ez2, csub_z2e
end interface
interface csub
   module procedure csub_cc, csub_ce, csub_ec, csub_cz0, csub_z0c, csub_cz1, csub_z1c, &
      csub_cz2, csub_z2c, csub_cr0, csub_r0c, csub_cr1, csub_r1c, csub_cr2, csub_r2c, &
      csub_ez0, csub_z0e, csub_ez1, csub_z1e, csub_ez2, csub_z2e
end interface csub
interface operator(*)
   module procedure cmultiply_cc, cmul_ce, cmul_ec, cmul_cz0, cmul_z0c, cmul_cz1, cmul_z1c, &
      cmul_cz2, cmul_z2c, cmul_cr0, cmul_r0c, cmul_cr1, cmul_r1c, cmul_cr2, cmul_r2c, &
      cmul_ez0, cmul_z0e, cmul_ez1, cmul_z1e, cmul_ez2, cmul_z2e
end interface
interface cmultiply
   module procedure cmultiply_cc, cmul_ce, cmul_ec, cmul_cz0, cmul_z0c, cmul_cz1, cmul_z1c, &
      cmul_cz2, cmul_z2c, cmul_cr0, cmul_r0c, cmul_cr1, cmul_r1c, cmul_cr2, cmul_r2c, &
      cmul_ez0, cmul_z0e, cmul_ez1, cmul_z1e, cmul_ez2, cmul_z2e
end interface cmultiply
interface operator(.mm.)
   module procedure cmatmul_cc, cmm_ce, cmm_ec, cmm_cz0, cmm_z0c, cmm_cz1, cmm_z1c, cmm_cz2, &
      cmm_z2c, cmm_cr0, cmm_r0c, cmm_cr1, cmm_r1c, cmm_cr2, cmm_r2c, cmm_ez0, cmm_z0e, &
      cmm_ez1, cmm_z1e, cmm_ez2, cmm_z2e
end interface
interface matmul
   module procedure cmatmul_cc, cmm_ce, cmm_ec, cmm_cz0, cmm_z0c, cmm_cz1, cmm_z1c, cmm_cz2, &
      cmm_z2c, cmm_cr0, cmm_r0c, cmm_cr1, cmm_r1c, cmm_cr2, cmm_r2c, cmm_ez0, cmm_z0e, &
      cmm_ez1, cmm_z1e, cmm_ez2, cmm_z2e
end interface matmul
interface cmatmul
   module procedure cmatmul_cc, cmm_ce, cmm_ec, cmm_cz0, cmm_z0c, cmm_cz1, cmm_z1c, cmm_cz2, &
      cmm_z2c, cmm_cr0, cmm_r0c, cmm_cr1, cmm_r1c, cmm_cr2, cmm_r2c, cmm_ez0, cmm_z0e, &
      cmm_ez1, cmm_z1e, cmm_ez2, cmm_z2e
end interface cmatmul
interface operator(==)
   module procedure cequality_cc, ceq_ce, ceq_ec, ceq_cz0, ceq_z0c, ceq_cz1, ceq_z1c, ceq_cz2, &
      ceq_z2c, ceq_cr0, ceq_r0c, ceq_cr1, ceq_r1c, ceq_cr2, ceq_r2c, ceq_ez0, ceq_z0e, &
      ceq_ez1, ceq_z1e, ceq_ez2, ceq_z2e
end interface
interface cequality
   module procedure cequality_cc, ceq_ce, ceq_ec, ceq_cz0, ceq_z0c, ceq_cz1, ceq_z1c, ceq_cz2, &
      ceq_z2c, ceq_cr0, ceq_r0c, ceq_cr1, ceq_r1c, ceq_cr2, ceq_r2c, ceq_ez0, ceq_z0e, &
      ceq_ez1, ceq_z1e, ceq_ez2, ceq_z2e
end interface cequality

contains

! ================================ helpers ================================================

!> the real expression of a part (id 0: absent)
recursive type(expr) function ex(id) result(e)
integer, intent(in) :: id
e%id = id
end function ex

!> a complex expression from its parts (either may have id 0, not both)
recursive type(cexpr) function mkc(re, im) result(c)
type(expr), intent(in) :: re, im
c%re = re%id
c%im = im%id
if (re%id /= 0) then
   c%rows = nrows(re)
   c%cols = ncols(re)
else if (im%id /= 0) then
   c%rows = nrows(im)
   c%cols = ncols(im)
else
   call raise_error(cvf_value_error, 'complex expression without parts')
end if
end function mkc

recursive type(expr) function zeros_e(m, n) result(e)
integer, intent(in) :: m, n
real(kind=dp), allocatable :: z(:, :)
allocate (z(m, n))
z = 0.0_dp
e = constant(z)
end function zeros_e

!> the part, or zeros of the shape of the other part when it is absent (cvxpy's
!> Constant(np.zeros(shape)) fill of separable_canon and equality_canon)
recursive type(expr) function re_or_zero(c) result(e)
type(cexpr), intent(in) :: c
if (c%re /= 0) then
   e%id = c%re
else
   e = zeros_e(nrows(ex(c%im)), ncols(ex(c%im)))
end if
end function re_or_zero

recursive type(expr) function im_or_zero(c) result(e)
type(cexpr), intent(in) :: c
if (c%im /= 0) then
   e%id = c%im
else
   e = zeros_e(nrows(ex(c%re)), ncols(ex(c%re)))
end if
end function im_or_zero

!> the row-major entries of a matrix as a row (cvxpy's hstack over the rows of x)
recursive type(expr) function row_major_row(a) result(e)
type(expr), intent(in) :: a
if (ncols(a) == 1) then
   e = transpose(vec(a))
else
   e = transpose(vec(transpose(a)))
end if
end function row_major_row

recursive logical function herm_data(re, im)
real(kind=dp), intent(in) :: re(:, :), im(:, :)
real(kind=dp) :: tol
herm_data = .false.
if (size(re, 1) /= size(re, 2)) return
tol = 1.0e-10_dp*max(1.0_dp, maxval(abs(re)), maxval(abs(im)))
herm_data = all(abs(re - transpose(re)) <= tol) .and. all(abs(im + transpose(im)) <= tol)
end function herm_data

! ================================ leaves =================================================

!> cvxpy's Variable(shape, complex=True), imag=True or hermitian=True (Complex2Real's
!> variable canonicalizer creates the real variables of the parts)
recursive type(cexpr) function cvariable(rows, cols, name, imag, hermitian) result(c)
integer, intent(in), optional :: rows, cols
character(len=*), intent(in), optional :: name
logical, intent(in), optional :: imag, hermitian
integer :: m, n
logical :: im, hm
type(expr) :: r, i, v
character(len=:), allocatable :: nm
m = 1
n = 1
if (present(rows)) m = rows
if (present(cols)) n = cols
im = .false.
hm = .false.
if (present(imag)) im = imag
if (present(hermitian)) hm = hermitian
if (hm .and. m /= n) call raise_error(cvf_value_error, &
   'cvariable: Hermitian variables must be square')
if (present(name)) then
   nm = name
else
   nm = ''
end if
c%leaf = 1
if (im) then
   i = named_var(m, n, nm, '_imag')
   c = mkc(ex(0), i)
   c%leaf = 1
   c%im_leaf = i%id
else if (hm) then
   if (len(nm) > 0) then
      r = variable(m, n, symmetric=.true., name=nm//'_real')
   else
      r = variable(m, n, symmetric=.true.)
   end if
   if (n > 1) then
      v = named_var(n*(n - 1)/2, 1, nm, '_imag')
      i%id = new_node(k_linmap, n, n, args=[v%id], ipar=[2], sdata=skew_map(n))
   else
      i = zeros_e(1, 1)
   end if
   c = mkc(r, i)
   c%leaf = 1
   c%herm = .true.
   c%re_leaf = r%id
   if (n > 1) c%im_leaf = v%id
   c%compact = .true.
else
   r = named_var(m, n, nm, '_real')
   i = named_var(m, n, nm, '_imag')
   c = mkc(r, i)
   c%leaf = 1
   c%re_leaf = r%id
   c%im_leaf = i%id
end if
contains
   recursive type(expr) function named_var(mm, nn, base, suffix) result(e)
   integer, intent(in) :: mm, nn
   character(len=*), intent(in) :: base, suffix
   if (len(base) > 0) then
      e = variable(mm, nn, name=base//suffix)
   else
      e = variable(mm, nn)
   end if
   end function named_var
end function cvariable

!> vec(U - U'), U the strictly upper triangular matrix filled row by row from a vector of
!> n(n-1)/2 entries (cvxpy's skew_symmetric_wrap(vec_to_upper_tri(v, strict=True) - ...'))
recursive function skew_map(n) result(s)
integer, intent(in) :: n
type(csc_matrix) :: s
integer :: i, j, k
integer, allocatable :: r(:), c(:)
real(kind=dp), allocatable :: v(:)
allocate (r(n*(n - 1)), c(n*(n - 1)), v(n*(n - 1)))
k = 0
do i = 1, n
   do j = i + 1, n
      k = k + 1
      r(2*k - 1) = i + (j - 1)*n
      c(2*k - 1) = k
      v(2*k - 1) = 1.0_dp
      r(2*k) = j + (i - 1)*n
      c(2*k) = k
      v(2*k) = -1.0_dp
   end do
end do
s = csc_from_triplets(n*n, n*(n - 1)/2, r, c, v)
end function skew_map

!> cvxpy's Parameter(shape, complex=True), imag=True or hermitian=True: the real
!> parameters <name>_real and <name>_imag of the parts (a Hermitian parameter has the strict
!> upper triangle of its imaginary part as a vector parameter, as cvxpy's _param_canon)
recursive type(cexpr) function cparameter(rows, cols, name, imag, hermitian) result(c)
integer, intent(in), optional :: rows, cols
character(len=*), intent(in), optional :: name
logical, intent(in), optional :: imag, hermitian
integer :: m, n
logical :: im, hm
type(expr) :: r, i, v
character(len=:), allocatable :: nm
m = 1
n = 1
if (present(rows)) m = rows
if (present(cols)) n = cols
im = .false.
hm = .false.
if (present(imag)) im = imag
if (present(hermitian)) hm = hermitian
if (hm .and. m /= n) call raise_error(cvf_value_error, &
   'cparameter: Hermitian parameters must be square')
nm = 'cparam'
if (present(name)) nm = name
if (im) then
   i = parameter(m, n, name=nm//'_imag')
   c = mkc(ex(0), i)
   c%im_leaf = i%id
else if (hm) then
   r = parameter(m, n, name=nm//'_real')
   if (n > 1) then
      v = parameter(n*(n - 1)/2, 1, name=nm//'_imag')
      i%id = new_node(k_linmap, n, n, args=[v%id], ipar=[2], sdata=skew_map(n))
   else
      i = zeros_e(1, 1)
   end if
   c = mkc(r, i)
   c%herm = .true.
   c%re_leaf = r%id
   if (n > 1) c%im_leaf = v%id
   c%compact = .true.
else
   r = parameter(m, n, name=nm//'_real')
   i = parameter(m, n, name=nm//'_imag')
   c = mkc(r, i)
   c%re_leaf = r%id
   c%im_leaf = i%id
end if
c%leaf = 2
end function cparameter

!> set the value of a complex variable or parameter (the values of its real leaves)
recursive subroutine cset_value2(c, z)
type(cexpr), intent(in) :: c
complex(kind=dp), intent(in) :: z(:, :)
integer :: i, j, k, n
real(kind=dp), allocatable :: u(:)
type(expr) :: e
if (c%leaf /= 1 .and. c%leaf /= 2) &
   call raise_error(cvf_type_error, 'set_value: only complex leaves have values')
if (size(z, 1) /= c%rows .or. size(z, 2) /= c%cols) &
   call raise_error(cvf_value_error, 'set_value: invalid dimensions')
if (c%compact) then
   if (.not. herm_data(real(z), aimag(z))) &
      call raise_error(cvf_value_error, 'set_value: the value must be Hermitian')
end if
if (c%re_leaf /= 0) then
   e%id = c%re_leaf
   call set_value(e, real(z, dp))
end if
if (c%im_leaf /= 0) then
   e%id = c%im_leaf
   if (c%compact) then
      n = c%rows
      allocate (u(n*(n - 1)/2))
      k = 0
      do i = 1, n
         do j = i + 1, n
            k = k + 1
            u(k) = aimag(z(i, j))
         end do
      end do
      call set_value(e, u)
   else
      call set_value(e, aimag(z))
   end if
end if
end subroutine cset_value2

recursive subroutine cset_value1(c, z)
type(cexpr), intent(in) :: c
complex(kind=dp), intent(in) :: z(:)
if (size(z) /= c%rows*c%cols) call raise_error(cvf_value_error, &
   'set_value: invalid dimensions')
call cset_value2(c, reshape(z, [c%rows, c%cols]))
end subroutine cset_value1

recursive subroutine cset_value0(c, z)
type(cexpr), intent(in) :: c
complex(kind=dp), intent(in) :: z
call cset_value1(c, [z])
end subroutine cset_value0

!> cvxpy's Constant of complex data (constant_canon): both parts, or only the imaginary part
!> when the real part is negligible (max |re| < 1e-5 <= max |im|, cvxpy's is_imag)
recursive type(cexpr) function cconstant_z2(z) result(c)
complex(kind=dp), intent(in) :: z(:, :)
real(kind=dp) :: rmax, imax
rmax = 0.0_dp
imax = 0.0_dp
if (size(z) > 0) then
   rmax = maxval(abs(real(z, dp)))
   imax = maxval(abs(aimag(z)))
end if
if (imax >= 1.0e-5_dp .and. rmax < 1.0e-5_dp) then
   c = mkc(ex(0), constant(aimag(z)))
else
   c = mkc(constant(real(z, dp)), constant(aimag(z)))
end if
c%leaf = 3
if (size(z, 1) == size(z, 2)) c%herm = herm_data(real(z, dp), aimag(z))
end function cconstant_z2

recursive type(cexpr) function cconstant_z1(z) result(c)
complex(kind=dp), intent(in) :: z(:)
c = cconstant_z2(reshape(z, [size(z), 1]))
end function cconstant_z1

recursive type(cexpr) function cconstant_z0(z) result(c)
complex(kind=dp), intent(in) :: z
c = cconstant_z2(reshape([z], [1, 1]))
end function cconstant_z0

recursive type(cexpr) function cconstant_r2(x) result(c)
real(kind=dp), intent(in) :: x(:, :)
c = as_cexpr(constant(x))
end function cconstant_r2

recursive type(cexpr) function cconstant_r1(x) result(c)
real(kind=dp), intent(in) :: x(:)
c = as_cexpr(constant(x))
end function cconstant_r1

recursive type(cexpr) function cconstant_r0(x) result(c)
real(kind=dp), intent(in) :: x
c = as_cexpr(constant(x))
end function cconstant_r0

!> a real expression as a complex one (no imaginary part)
recursive type(cexpr) function as_cexpr(e) result(c)
type(expr), intent(in) :: e
c = mkc(e, ex(0))
end function as_cexpr

!> the complex expression re + i im from real expressions (im optional)
recursive type(cexpr) function cplx(re, im) result(c)
type(expr), intent(in) :: re
type(expr), intent(in), optional :: im
if (present(im)) then
   if (nrows(re) /= nrows(im) .or. ncols(re) /= ncols(im)) &
      call raise_error(cvf_value_error, 'cplx: the parts must have the same shape')
   c = mkc(re, im)
else
   c = mkc(re, ex(0))
end if
end function cplx

! ================================ values and analysis ====================================

!> numeric value (NaN where a leaf has no value)
recursive function cvalue(c) result(z)
type(cexpr), intent(in) :: c
complex(kind=dp), allocatable :: z(:, :)
real(kind=dp), allocatable :: r(:, :), i(:, :)
allocate (r(c%rows, c%cols), i(c%rows, c%cols))
r = 0.0_dp
i = 0.0_dp
if (c%re /= 0) r = value(ex(c%re))
if (c%im /= 0) i = value(ex(c%im))
z = cmplx(r, i, kind=dp)
end function cvalue

recursive function cvalue_vec(c) result(z)
type(cexpr), intent(in) :: c
complex(kind=dp), allocatable :: z(:)
complex(kind=dp), allocatable :: a(:, :)
a = cvalue(c)
z = reshape(a, [size(a)])
end function cvalue_vec

!> no imaginary part (cvxpy's is_real, from the parts left by complex2real)
recursive logical function is_real(c)
type(cexpr), intent(in) :: c
is_real = c%im == 0
end function is_real

!> no real part
recursive logical function is_imag(c)
type(cexpr), intent(in) :: c
is_imag = c%re == 0
end function is_imag

recursive logical function is_complex(c)
type(cexpr), intent(in) :: c
is_complex = c%im /= 0
end function is_complex

!> cvxpy's is_hermitian: Hermitian leaves and constants, and the atoms that keep the
!> property; a real expression is Hermitian when it is symmetric
recursive logical function is_hermitian(c)
type(cexpr), intent(in) :: c
if (c%rows /= c%cols) then
   is_hermitian = .false.
else if (c%herm) then
   is_hermitian = .true.
else if (c%im == 0) then
   is_hermitian = is_symmetric_id(c%re)
else
   is_hermitian = .false.
end if
end function is_hermitian

recursive logical function c_affine(c)
type(cexpr), intent(in) :: c
c_affine = .true.
if (c%re /= 0) c_affine = is_affine_id(c%re)
if (c%im /= 0) c_affine = c_affine .and. is_affine_id(c%im)
end function c_affine

recursive logical function c_constant(c)
type(cexpr), intent(in) :: c
c_constant = .true.
if (c%re /= 0) c_constant = is_constant_id(c%re)
if (c%im /= 0) c_constant = c_constant .and. is_constant_id(c%im)
end function c_constant

recursive function tb_cvalue(self) result(z)
class(cexpr), intent(in) :: self
complex(kind=dp), allocatable :: z(:, :)
z = cvalue(cexpr_copy(self))
end function tb_cvalue

recursive function tb_cvalue_vec(self) result(z)
class(cexpr), intent(in) :: self
complex(kind=dp), allocatable :: z(:)
z = cvalue_vec(cexpr_copy(self))
end function tb_cvalue_vec

recursive type(cexpr) function cexpr_copy(self) result(c)
class(cexpr), intent(in) :: self
c%re = self%re
c%im = self%im
c%rows = self%rows
c%cols = self%cols
c%herm = self%herm
c%leaf = self%leaf
c%re_leaf = self%re_leaf
c%im_leaf = self%im_leaf
c%compact = self%compact
end function cexpr_copy

recursive logical function tb_is_real(self)
class(cexpr), intent(in) :: self
tb_is_real = is_real(cexpr_copy(self))
end function tb_is_real

recursive logical function tb_is_imag(self)
class(cexpr), intent(in) :: self
tb_is_imag = is_imag(cexpr_copy(self))
end function tb_is_imag

recursive logical function tb_is_complex(self)
class(cexpr), intent(in) :: self
tb_is_complex = is_complex(cexpr_copy(self))
end function tb_is_complex

recursive logical function tb_is_hermitian(self)
class(cexpr), intent(in) :: self
tb_is_hermitian = is_hermitian(cexpr_copy(self))
end function tb_is_hermitian

recursive logical function tb_is_affine(self)
class(cexpr), intent(in) :: self
tb_is_affine = c_affine(cexpr_copy(self))
end function tb_is_affine

recursive logical function tb_is_constant(self)
class(cexpr), intent(in) :: self
tb_is_constant = c_constant(cexpr_copy(self))
end function tb_is_constant

recursive type(expr) function tb_real(self) result(e)
class(cexpr), intent(in) :: self
e = creal(cexpr_copy(self))
end function tb_real

recursive type(expr) function tb_imag(self) result(e)
class(cexpr), intent(in) :: self
e = cimag(cexpr_copy(self))
end function tb_imag

recursive type(cexpr) function tb_conj(self) result(c)
class(cexpr), intent(in) :: self
c = cconj(cexpr_copy(self))
end function tb_conj

recursive type(cexpr) function tb_transpose(self) result(c)
class(cexpr), intent(in) :: self
c = ctransp(cexpr_copy(self))
end function tb_transpose

recursive type(cexpr) function tb_ctranspose(self) result(c)
class(cexpr), intent(in) :: self
c = ctranspose(cexpr_copy(self))
end function tb_ctranspose

! ================================ real, imag, conj =======================================

!> cvxpy's real (real_canon): the real part, 0*imag when there is none
recursive type(expr) function creal(c) result(e)
type(cexpr), intent(in) :: c
if (c%re == 0) then
   e = 0.0_dp*ex(c%im)
else
   e%id = c%re
end if
end function creal

!> cvxpy's imag (imag_canon): the imaginary part, 0*real when there is none
recursive type(expr) function cimag(c) result(e)
type(cexpr), intent(in) :: c
if (c%im == 0) then
   e = 0.0_dp*ex(c%re)
else
   e%id = c%im
end if
end function cimag

!> cvxpy's conj (conj_canon)
recursive type(cexpr) function cconj(c) result(r)
type(cexpr), intent(in) :: c
if (c%im == 0) then
   r = mkc(ex(c%re), ex(0))
else
   r = mkc(ex(c%re), -ex(c%im))
end if
r%herm = is_hermitian(c)
end function cconj

! ================================ separable atoms ========================================

!> -c (NegExpression)
recursive type(cexpr) function cneg(c) result(r)
type(cexpr), intent(in) :: c
type(expr) :: a, b
if (c%re /= 0) a = -ex(c%re)
if (c%im /= 0) b = -ex(c%im)
r = mkc(a, b)
r%herm = is_hermitian(c)
end function cneg

!> a + b (AddExpression, separable_canon)
recursive type(cexpr) function cadd_cc(a, b) result(r)
type(cexpr), intent(in) :: a, b
if (a%im == 0 .and. b%im == 0) then
   r = mkc(ex(a%re) + ex(b%re), ex(0))
else if (a%re == 0 .and. b%re == 0) then
   r = mkc(ex(0), ex(a%im) + ex(b%im))
else
   r = mkc(re_or_zero(a) + re_or_zero(b), im_or_zero(a) + im_or_zero(b))
end if
r%herm = r%rows == r%cols .and. is_hermitian(a) .and. is_hermitian(b)
end function cadd_cc

!> a - b = a + (-b)
recursive type(cexpr) function csub_cc(a, b) result(r)
type(cexpr), intent(in) :: a, b
r = cadd_cc(a, cneg(b))
end function csub_cc

!> transpose (separable)
recursive type(cexpr) function ctransp(c) result(r)
type(cexpr), intent(in) :: c
type(expr) :: a, b
if (c%re /= 0) a = transpose(ex(c%re))
if (c%im /= 0) b = transpose(ex(c%im))
r = mkc(a, b)
r%herm = is_hermitian(c)
end function ctransp

!> conjugate transpose, cvxpy's .H (transpose of conj; the transpose of a real expression)
recursive type(cexpr) function ctranspose(c) result(r)
type(cexpr), intent(in) :: c
if (c%im == 0) then
   r = ctransp(c)
else
   r = ctransp(cconj(c))
end if
end function ctranspose

!> sum of all entries, or along dim (as sum of real expressions)
recursive type(cexpr) function csum(c, dim, keepdims) result(r)
type(cexpr), intent(in) :: c
integer, intent(in), optional :: dim
logical, intent(in), optional :: keepdims
type(expr) :: a, b
if (c%re /= 0) a = sum(ex(c%re), dim, keepdims)
if (c%im /= 0) b = sum(ex(c%im), dim, keepdims)
r = mkc(a, b)
end function csum

recursive type(cexpr) function cindex_1(c, i) result(r)
type(cexpr), intent(in) :: c
integer, intent(in) :: i
type(expr) :: a, b
if (c%re /= 0) a = index(ex(c%re), i)
if (c%im /= 0) b = index(ex(c%im), i)
r = mkc(a, b)
end function cindex_1

recursive type(cexpr) function cindex_2(c, i, j) result(r)
type(cexpr), intent(in) :: c
integer, intent(in) :: i, j
type(expr) :: a, b
if (c%re /= 0) a = index(ex(c%re), i, j)
if (c%im /= 0) b = index(ex(c%im), i, j)
r = mkc(a, b)
end function cindex_2

recursive type(cexpr) function cindex_v(c, idx) result(r)
type(cexpr), intent(in) :: c
integer, intent(in) :: idx(:)
type(expr) :: a, b
if (c%re /= 0) a = index(ex(c%re), idx)
if (c%im /= 0) b = index(ex(c%im), idx)
r = mkc(a, b)
end function cindex_v

recursive type(cexpr) function cindex_vv(c, rows, cols) result(r)
type(cexpr), intent(in) :: c
integer, intent(in) :: rows(:), cols(:)
type(expr) :: a, b
if (c%re /= 0) a = index(ex(c%re), rows, cols)
if (c%im /= 0) b = index(ex(c%im), rows, cols)
r = mkc(a, b)
end function cindex_vv

!> the block c(r1:r2:rstep, c1:c2:cstep), as slice of real expressions
recursive type(cexpr) function cslice(c, r1, r2, c1, c2, rstep, cstep) result(r)
type(cexpr), intent(in) :: c
integer, intent(in) :: r1, r2
integer, intent(in), optional :: c1, c2, rstep, cstep
type(expr) :: a, b
if (c%re /= 0) a = slice(ex(c%re), r1, r2, c1, c2, rstep, cstep)
if (c%im /= 0) b = slice(ex(c%im), r1, r2, c1, c2, rstep, cstep)
r = mkc(a, b)
end function cslice

recursive type(cexpr) function creshape(c, shape) result(r)
type(cexpr), intent(in) :: c
integer, intent(in) :: shape(2)
type(expr) :: a, b
if (c%re /= 0) a = reshape(ex(c%re), shape)
if (c%im /= 0) b = reshape(ex(c%im), shape)
r = mkc(a, b)
end function creshape

recursive type(cexpr) function cvec(c) result(r)
type(cexpr), intent(in) :: c
r = creshape(c, [c%rows*c%cols, 1])
end function cvec

!> concatenation of a list (separable_canon with the zero fill of missing parts);
!> how = 1 hstack, 2 vstack
recursive type(cexpr) function cstack(list, how) result(r)
type(cexpr), intent(in) :: list(:)
integer, intent(in) :: how
type(expr), allocatable :: a(:), b(:)
integer :: i, k
allocate (a(size(list)), b(size(list)))
if (all(list%im == 0)) then
   k = 1
else if (all(list%re == 0)) then
   k = 2
else
   k = 3
end if
do i = 1, size(list)
   select case (k)
   case (1)
      a(i)%id = list(i)%re
   case (2)
      b(i)%id = list(i)%im
   case default
      a(i) = re_or_zero(list(i))
      b(i) = im_or_zero(list(i))
   end select
end do
select case (k)
case (1)
   r = mkc(stack(a), ex(0))
case (2)
   r = mkc(ex(0), stack(b))
case default
   r = mkc(stack(a), stack(b))
end select
contains
   recursive type(expr) function stack(l) result(e)
   type(expr), intent(in) :: l(:)
   if (how == 1) then
      e = hstack(l)
   else
      e = vstack(l)
   end if
   end function stack
end function cstack

!> horizontal concatenation of complex expressions
recursive type(cexpr) function chstack(list) result(r)
type(cexpr), intent(in) :: list(:)
r = cstack(list, 1)
end function chstack

!> vertical concatenation of complex expressions
recursive type(cexpr) function cvstack(list) result(r)
type(cexpr), intent(in) :: list(:)
r = cstack(list, 2)
end function cvstack

!> block matrix (cvxpy's bmat: vstack of hstacks)
recursive type(cexpr) function cbmat(blocks) result(r)
type(cexpr), intent(in) :: blocks(:, :)
type(cexpr), allocatable :: rows(:)
integer :: i
allocate (rows(size(blocks, 1)))
do i = 1, size(blocks, 1)
   rows(i) = chstack(blocks(i, :))
end do
r = cvstack(rows)
end function cbmat

!> trace (trace_canon): the trace of a Hermitian matrix has no imaginary part
recursive type(cexpr) function ctrace(c) result(r)
type(cexpr), intent(in) :: c
type(expr) :: a, b
if (c%rows /= c%cols) call raise_error(cvf_value_error, 'trace: argument must be square')
if (c%re /= 0) a = trace(ex(c%re))
if (c%im /= 0 .and. .not. is_hermitian(c)) b = trace(ex(c%im))
if (a%id == 0 .and. b%id == 0) a = zeros_e(1, 1)
r = mkc(a, b)
end function ctrace

!> diag: of a vector the diagonal matrix, of a square matrix its k-th diagonal (separable)
recursive type(cexpr) function cdiag(c, k) result(r)
type(cexpr), intent(in) :: c
integer, intent(in), optional :: k
type(expr) :: a, b
integer :: kk
kk = 0
if (present(k)) kk = k
if (c%re /= 0) a = diag(ex(c%re), kk)
if (c%im /= 0) b = diag(ex(c%im), kk)
r = mkc(a, b)
! cvxpy's diag_vec.is_hermitian: k == 0 and a real argument
r%herm = (c%rows == 1 .or. c%cols == 1) .and. kk == 0 .and. c%im == 0
end function cdiag

recursive type(cexpr) function cupper_tri(c) result(r)
type(cexpr), intent(in) :: c
type(expr) :: a, b
if (c%re /= 0) a = upper_tri(ex(c%re))
if (c%im /= 0) b = upper_tri(ex(c%im))
r = mkc(a, b)
end function cupper_tri

recursive type(cexpr) function ccumsum(c, dim) result(r)
type(cexpr), intent(in) :: c
integer, intent(in), optional :: dim
type(expr) :: a, b
if (c%re /= 0) a = cumsum(ex(c%re), dim)
if (c%im /= 0) b = cumsum(ex(c%im), dim)
r = mkc(a, b)
end function ccumsum

recursive type(cexpr) function cpromote(c, rows, cols) result(r)
type(cexpr), intent(in) :: c
integer, intent(in) :: rows, cols
type(expr) :: a, b
if (c%re /= 0) a = promote(ex(c%re), rows, cols)
if (c%im /= 0) b = promote(ex(c%im), rows, cols)
r = mkc(a, b)
end function cpromote

! ================================ products ===============================================

!> the binary atom op applied to two parts, absent if either is (aff_canon's join)
recursive type(expr) function join(op, a, b) result(e)
integer, intent(in) :: op, a, b
if (a == 0 .or. b == 0) return
select case (op)
case (op_multiply)
   e = multiply(ex(a), ex(b))
case (op_matmul)
   e = mm(ex(a), ex(b))
case (op_kron)
   e = kron(ex(a), ex(b))
case (op_conv)
   e = conv(ex(a), ex(b))
case (op_div)
   e = divide(ex(a), ex(b))
end select
end function join

!> aff_canon's add: lh + rh (or lh - rh), either may be absent
recursive type(expr) function addh(lh, rh, negate) result(e)
type(expr), intent(in) :: lh, rh
logical, intent(in) :: negate
type(expr) :: r
r = rh
if (r%id /= 0 .and. negate) r = -r
if (lh%id == 0) then
   e = r
else if (r%id == 0) then
   e = lh
else
   e = lh + r
end if
end function addh

!> multiply_like_canon: (ar + i ai) op (br + i bi)
recursive type(cexpr) function mul_like(op, a, b) result(r)
integer, intent(in) :: op
type(cexpr), intent(in) :: a, b
type(expr) :: rr, ii, ri, ir
rr = join(op, a%re, b%re)
ii = join(op, a%im, b%im)
ri = join(op, a%re, b%im)
ir = join(op, a%im, b%re)
r = mkc(addh(rr, ii, .true.), addh(ri, ir, .false.))
end function mul_like

!> elementwise product (cvxpy's multiply)
recursive type(cexpr) function cmultiply_cc(a, b) result(r)
type(cexpr), intent(in) :: a, b
r = mul_like(op_multiply, a, b)
r%herm = r%rows == r%cols .and. is_hermitian(a) .and. is_hermitian(b)
end function cmultiply_cc

!> matrix product (cvxpy's @)
recursive type(cexpr) function cmatmul_cc(a, b) result(r)
type(cexpr), intent(in) :: a, b
r = mul_like(op_matmul, a, b)
end function cmatmul_cc

!> Kronecker product (one operand constant)
recursive type(cexpr) function ckron(a, b) result(r)
type(cexpr), intent(in) :: a, b
r = mul_like(op_kron, a, b)
end function ckron

!> 1-d convolution (one operand constant)
recursive type(cexpr) function cconv(a, b) result(r)
type(cexpr), intent(in) :: a, b
r = mul_like(op_conv, a, b)
end function cconv

!> division by a constant (div_canon): a real divisor divides the parts; for a complex one
!> z/c = z conj(c)/|c|^2
recursive type(cexpr) function cdiv_cc(a, b) result(r)
type(cexpr), intent(in) :: a, b
type(expr) :: rc, ic, abs_sq, recip_re, recip_im
if (b%im == 0) then
   r = mul_like(op_div, a, b)
   return
end if
ic = ex(b%im)
if (b%re == 0) then
   rc = zeros_e(nrows(ic), ncols(ic))
else
   rc = ex(b%re)
end if
abs_sq = multiply(rc, rc) + multiply(ic, ic)
recip_re = divide(rc, abs_sq)
recip_im = divide(-ic, abs_sq)
r = mkc(addh(mulp(a%re, recip_re), mulp(a%im, recip_im), .true.), &
   addh(mulp(a%re, recip_im), mulp(a%im, recip_re), .false.))
contains
   recursive type(expr) function mulp(x, y) result(e)
   integer, intent(in) :: x
   type(expr), intent(in) :: y
   if (x /= 0) e = multiply(ex(x), y)
   end function mulp
end function cdiv_cc

recursive type(cexpr) function cdiv_ce(a, b) result(r)
type(cexpr), intent(in) :: a
type(expr), intent(in) :: b
r = cdiv_cc(a, as_cexpr(b))
end function cdiv_ce

recursive type(cexpr) function cdiv_cz0(a, b) result(r)
type(cexpr), intent(in) :: a
complex(kind=dp), intent(in) :: b
r = cdiv_cc(a, cconstant(b))
end function cdiv_cz0

recursive type(cexpr) function cdiv_cr0(a, b) result(r)
type(cexpr), intent(in) :: a
real(kind=dp), intent(in) :: b
r = cdiv_cc(a, cconstant(b))
end function cdiv_cr0

recursive type(cexpr) function cdiv_cz2(a, b) result(r)
type(cexpr), intent(in) :: a
complex(kind=dp), intent(in) :: b(:, :)
r = cdiv_cc(a, cconstant(b))
end function cdiv_cz2

recursive type(cexpr) function cdiv_cr2(a, b) result(r)
type(cexpr), intent(in) :: a
real(kind=dp), intent(in) :: b(:, :)
r = cdiv_cc(a, cconstant(b))
end function cdiv_cr2

recursive type(cexpr) function cdiv_ez0(a, b) result(r)
type(expr), intent(in) :: a
complex(kind=dp), intent(in) :: b
r = cdiv_cc(as_cexpr(a), cconstant(b))
end function cdiv_ez0

recursive type(cexpr) function cdiv_ez2(a, b) result(r)
type(expr), intent(in) :: a
complex(kind=dp), intent(in) :: b(:, :)
r = cdiv_cc(as_cexpr(a), cconstant(b))
end function cdiv_ez2

! ================================ atoms of complex arguments =============================

!> elementwise modulus (abs_canon): of a complex argument the 2-norms of the columns of
!> [vec(re)'; vec(im)'], reshaped
recursive type(expr) function c_abs(c) result(e)
type(cexpr), intent(in) :: c
type(expr) :: s
if (c%re == 0) then
   e = abs(ex(c%im))
else if (c%im == 0) then
   e = abs(ex(c%re))
else
   s = vstack([transpose(vec(ex(c%re))), transpose(vec(ex(c%im)))])
   e = reshape(pnorm(s, 2.0_dp, dim=1), [c%rows, c%cols])
end if
end function c_abs

!> norm of a complex vector (or along dim): the norm of c_abs (pnorm_canon)
recursive type(expr) function cnorm(c, p, dim, keepdims) result(e)
type(cexpr), intent(in) :: c
real(kind=dp), intent(in) :: p
integer, intent(in), optional :: dim
logical, intent(in), optional :: keepdims
e = norm(c_abs(c), p, dim, keepdims)
end function cnorm

recursive type(expr) function cnorm2(c, dim) result(e)
type(cexpr), intent(in) :: c
integer, intent(in), optional :: dim
e = norm2(c_abs(c), dim)
end function cnorm2

recursive type(expr) function cpnorm(c, p, dim, keepdims, max_denom, approx) result(e)
type(cexpr), intent(in) :: c
real(kind=dp), intent(in) :: p
integer, intent(in), optional :: dim, max_denom
logical, intent(in), optional :: keepdims, approx
e = pnorm(c_abs(c), p, dim, keepdims, max_denom, approx)
end function cpnorm

recursive type(expr) function cnorm1(c, dim, keepdims) result(e)
type(cexpr), intent(in) :: c
integer, intent(in), optional :: dim
logical, intent(in), optional :: keepdims
e = norm1(c_abs(c), dim, keepdims)
end function cnorm1

recursive type(expr) function cnorm_inf(c, dim, keepdims) result(e)
type(cexpr), intent(in) :: c
integer, intent(in), optional :: dim
logical, intent(in), optional :: keepdims
e = norm_inf(c_abs(c), dim, keepdims)
end function cnorm_inf

!> quad_over_lin of a complex x (quad_over_lin_canon): of the 2 x n matrix whose rows are
!> the row-major entries of re(x) and im(x) (cvxpy's bmat([real, imag]))
recursive type(expr) function cquad_over_lin_ce(x, y) result(e)
type(cexpr), intent(in) :: x
type(expr), intent(in) :: y
if (x%im == 0) then
   e = quad_over_lin(ex(x%re), y)
else
   e = quad_over_lin(vstack([row_major_row(re_or_zero(x)), row_major_row(ex(x%im))]), y)
end if
end function cquad_over_lin_ce

recursive type(expr) function cquad_over_lin_cr0(x, y) result(e)
type(cexpr), intent(in) :: x
real(kind=dp), intent(in) :: y
e = cquad_over_lin_ce(x, constant(y))
end function cquad_over_lin_cr0

!> sum of the squared moduli (cvxpy's sum_squares = quad_over_lin(x, 1))
recursive type(expr) function csum_squares(c) result(e)
type(cexpr), intent(in) :: c
e = cquad_over_lin_ce(c, constant(1.0_dp))
end function csum_squares

!> x^H P x for a Hermitian P (quad_canon): with a complex x, the real quadratic form of
!> [re(x); im(x)] with [[re P, -im P], [im P, re P]]
recursive type(expr) function cquad_form_z2(x, p) result(e)
type(cexpr), intent(in) :: x
complex(kind=dp), intent(in) :: p(:, :)
real(kind=dp), allocatable :: pr(:, :), pi(:, :), blk(:, :)
integer :: n
n = size(p, 1)
pr = real(p, dp)
pi = aimag(p)
if (.not. herm_data(pr, pi)) call raise_error(cvf_value_error, &
   'Quadratic form matrices must be symmetric/Hermitian.')
if (x%im == 0) then
   e = quad_form(ex(x%re), pr)
else if (x%re == 0) then
   e = quad_form(ex(x%im), pr)
else
   allocate (blk(2*n, 2*n))
   blk(1:n, 1:n) = pr
   blk(1:n, n + 1:) = -pi
   blk(n + 1:, 1:n) = pi
   blk(n + 1:, n + 1:) = pr
   e = quad_form(vstack([vec(ex(x%re)), vec(ex(x%im))]), blk)
end if
end function cquad_form_z2

recursive type(expr) function cquad_form_r2(x, p) result(e)
type(cexpr), intent(in) :: x
real(kind=dp), intent(in) :: p(:, :)
e = cquad_form_z2(x, cmplx(p, 0.0_dp, kind=dp))
end function cquad_form_r2

! ================================ constraints ============================================

recursive type(cconstraint) function finish_cons(kind, re, im) result(cc)
integer, intent(in) :: kind
type(constraint), intent(in) :: re, im
cc%kind = kind
cc%re = re%id
cc%im = im%id
if (re%id /= 0 .and. im%id /= 0) then
   cc%cons = [re, im]
else if (re%id /= 0) then
   cc%cons = [re]
else
   cc%cons = [im]
end if
if (re%id /= 0) then
   cc%rows = cpool(re%id)%rows
   cc%cols = cpool(re%id)%cols
else
   cc%rows = cpool(im%id)%rows
   cc%cols = cpool(im%id)%cols
end if
end function finish_cons

!> a real constraint as a complex one (for uniform lists; its dual is real)
recursive type(cconstraint) function cconstraint_of(c) result(cc)
type(constraint), intent(in) :: c
type(constraint) :: none
cc = finish_cons(0, c, none)
end function cconstraint_of

!> lhs == rhs (equality_canon): the real parts, then the imaginary parts (zeros fill an
!> absent part); the dual is dual(real) + i dual(imag)
recursive type(cconstraint) function cequality_cc(a, b) result(cc)
type(cexpr), intent(in) :: a, b
type(constraint) :: cr, ci
if (a%im == 0 .and. b%im == 0) then
   cr = equality(ex(a%re), ex(b%re))
else
   ci = equality(im_or_zero(a), im_or_zero(b))
   if (a%re /= 0 .or. b%re /= 0) cr = equality(re_or_zero(a), re_or_zero(b))
end if
cc = finish_cons(cc_equality, cr, ci)
end function cequality_cc

!> x == 0 (zero_canon)
recursive type(cconstraint) function czero(c) result(cc)
type(cexpr), intent(in) :: c
type(constraint) :: cr, ci
if (c%im == 0) then
   cr = zero(ex(c%re))
else
   ci = zero(ex(c%im))
   if (c%re /= 0) cr = zero(ex(c%re))
end if
cc = finish_cons(cc_zero, cr, ci)
end function czero

!> X positive semidefinite, X Hermitian (psd_canon): the real dilation
!> [[re X, -im X], [im X, re X]] >> 0; the dual is (D11 + D22) + i (D21 - D12)
recursive type(cconstraint) function cpsd_1(x) result(cc)
type(cexpr), intent(in) :: x
type(constraint) :: c, none
type(expr) :: r, i
if (x%rows /= x%cols) call raise_error(cvf_value_error, &
   'Non-square matrix in positive definite constraint.')
if (x%im == 0) then
   c = psd(ex(x%re))
else
   i = ex(x%im)
   if (x%re == 0) then
      r = zeros_e(x%rows, x%cols)
   else
      r = ex(x%re)
   end if
   c = psd(bmat(reshape([r, i, -i, r], [2, 2])))
end if
cc = finish_cons(cc_psd, c, none)
cc%rows = x%rows
cc%cols = x%cols
end function cpsd_1

!> a >> b: a - b positive semidefinite
recursive type(cconstraint) function cpsd_2(a, b) result(cc)
type(cexpr), intent(in) :: a, b
cc = cpsd_1(csub_cc(a, b))
end function cpsd_2

!> x << 0: PSD(0 - x)
recursive type(cconstraint) function cnsd_1(x) result(cc)
type(cexpr), intent(in) :: x
cc = cpsd_1(csub_cc(as_cexpr(constant(0.0_dp)), x))
end function cnsd_1

!> a << b: b - a positive semidefinite
recursive type(cconstraint) function cnsd_2(a, b) result(cc)
type(cexpr), intent(in) :: a, b
cc = cpsd_1(csub_cc(b, a))
end function cnsd_2

!> second-order cone with a complex X (soc_canon): ||X(:, j)||_2 <= t(j) with the moduli of
!> the entries: a new variable f >= |vec(X)| (cones [f_k; re_k; im_k]) and SOC(t, f).  As in
!> cvxpy, the dual of a complex SOC constraint is not recovered (NaN).
recursive type(cconstraint) function csoc(t, x, axis) result(cc)
type(expr), intent(in) :: t
type(cexpr), intent(in) :: x
integer, intent(in), optional :: axis
type(constraint) :: c1, c2, none
type(expr) :: f, s
integer :: ax
ax = 0
if (present(axis)) ax = axis
if (x%im == 0) then
   c1 = soc(t, ex(x%re), ax)
   cc = finish_cons(0, c1, none)
else if (x%re == 0) then
   c1 = soc(t, ex(x%im), ax)
   cc = finish_cons(cc_soc, none, c1)
else
   f = variable(x%rows*x%cols)
   s = vstack([transpose(vec(ex(x%re))), transpose(vec(ex(x%im)))])
   c1 = soc(f, s, 0)
   c2 = soc(t, reshape(f, [x%rows, x%cols]), ax)
   cc%kind = cc_soc
   cc%cons = [c1, c2]
   cc%re = c2%id
   cc%rows = cpool(c2%id)%rows
   cc%cols = cpool(c2%id)%cols
end if
end function csoc

!> the dual value of a complex constraint (cvxpy's Complex2Real.invert); NaN before a solve
!> and for complex SOC constraints
recursive function cdual_value(cc) result(z)
type(cconstraint), intent(in) :: cc
complex(kind=dp), allocatable :: z(:, :)
real(kind=dp), allocatable :: d(:, :)
type(constraint) :: c
integer :: n
select case (cc%kind)
case (cc_psd)
   c%id = cc%re
   d = dual_value(c)
   n = cc%rows
   if (size(d, 1) == n) then
      z = cmplx(d, 0.0_dp, kind=dp)
   else
      z = cmplx(d(1:n, 1:n) + d(n + 1:, n + 1:), d(n + 1:, 1:n) - d(1:n, n + 1:), kind=dp)
   end if
case (cc_soc)
   allocate (z(cc%rows, cc%cols))
   z = cmplx(nan(), nan(), kind=dp)
case default
   allocate (z(cc%rows, cc%cols))
   z = (0.0_dp, 0.0_dp)
   if (cc%re /= 0) then
      c%id = cc%re
      z = z + dual_value(c)
   end if
   if (cc%im /= 0) then
      c%id = cc%im
      z = z + cmplx(0.0_dp, dual_value(c), kind=dp)
   end if
end select
end function cdual_value

recursive function tb_cdual_value(self) result(z)
class(cconstraint), intent(in) :: self
complex(kind=dp), allocatable :: z(:, :)
z = cdual_value(cc_copy(self))
end function tb_cdual_value

recursive function tb_cdual_vec(self) result(z)
class(cconstraint), intent(in) :: self
complex(kind=dp), allocatable :: z(:)
complex(kind=dp), allocatable :: a(:, :)
a = cdual_value(cc_copy(self))
z = reshape(a, [size(a)])
end function tb_cdual_vec

recursive type(cconstraint) function cc_copy(self) result(cc)
class(cconstraint), intent(in) :: self
cc%kind = self%kind
cc%re = self%re
cc%im = self%im
cc%rows = self%rows
cc%cols = self%cols
if (allocated(self%cons)) cc%cons = self%cons
end function cc_copy


! ================================ Hermitian matrix atoms =================================

!> cvxpy's symmetric_wrap: the identity map, marked (ipar = [1]) so that sym_expr of
!> cvf_atoms_psd knows the result is symmetric
recursive type(expr) function symmetric_wrap(a) result(e)
type(expr), intent(in) :: a
integer :: n
n = nrows(a)
e%id = new_node(k_linmap, n, n, args=[a%id], ipar=[1], sdata=csc_identity(n*n))
end function symmetric_wrap

!> cvxpy's is_skew_symmetric of a real expression: skew_symmetric_wrap (the imaginary part
!> of Hermitian leaves, a linear map marked ipar = [2]), its transpose, real constants
recursive logical function skew_id(id) result(res)
integer, intent(in) :: id
real(kind=dp), allocatable :: d(:, :)
res = .false.
if (pool(id)%rows /= pool(id)%cols) return
select case (pool(id)%kind)
case (k_constant)
   d = constant_data(id)
   res = all(abs(d + transpose(d)) <= 1.0e-10_dp*max(1.0_dp, maxval(abs(d))))
case (k_transpose)
   res = skew_id(pool(id)%args(1))
case (k_linmap)
   if (allocated(pool(id)%ipar)) res = pool(id)%ipar(1) == 2
end select
end function skew_id

!> cvxpy's expand_complex: [[re, -im], [im, re]] (zeros fill an absent part), wrapped as
!> symmetric when re is symmetric and im skew-symmetric
recursive type(expr) function expand_complex(c) result(e)
type(cexpr), intent(in) :: c
type(expr) :: r, i
r = re_or_zero(c)
i = im_or_zero(c)
e = bmat(reshape([r, i, -i, r], [2, 2]))
if (sym_expr(r%id) .and. skew_id(i%id)) e = symmetric_wrap(e)
end function expand_complex

!> the real matrix replacing a Hermitian argument (expand_and_reapply): the real part when
!> there is no imaginary part, else the dilation
recursive type(expr) function dilate(c) result(e)
type(cexpr), intent(in) :: c
if (c%im == 0) then
   e = ex(c%re)
else
   e = expand_complex(c)
end if
end function dilate

!> the real symmetric dilation [[re X, -im X], [im X, re X]] of a Hermitian X (cvxpy's
!> expand_complex), whose eigenvalues are those of X, each twice; X itself when it is real
recursive type(expr) function hermitian_dilation(c) result(e)
type(cexpr), intent(in) :: c
e = dilate(c)
end function hermitian_dilation

!> largest eigenvalue of a Hermitian matrix (hermitian_canon)
recursive type(expr) function clambda_max(c) result(e)
type(cexpr), intent(in) :: c
e = lambda_max(dilate(c))
end function clambda_max

!> smallest eigenvalue, cvxpy's -lambda_max(-X)
recursive type(expr) function clambda_min(c) result(e)
type(cexpr), intent(in) :: c
e = -clambda_max(cneg(c))
end function clambda_min

!> sum of the k largest eigenvalues (lambda_sum_largest_canon: of the dilation, 2k, halved)
recursive type(expr) function clambda_sum_largest(c, k) result(e)
type(cexpr), intent(in) :: c
real(kind=dp), intent(in) :: k
if (c%im == 0) then
   e = lambda_sum_largest(ex(c%re), k)
else
   e = lambda_sum_largest(dilate(c), 2.0_dp*k)/2.0_dp
end if
end function clambda_sum_largest

!> sum of the k smallest eigenvalues, cvxpy's -lambda_sum_largest(-X, k)
recursive type(expr) function clambda_sum_smallest(c, k) result(e)
type(cexpr), intent(in) :: c
real(kind=dp), intent(in) :: k
e = -clambda_sum_largest(cneg(c), k)
end function clambda_sum_smallest

!> largest singular value (hermitian_canon)
recursive type(expr) function csigma_max(c) result(e)
type(cexpr), intent(in) :: c
e = sigma_max(dilate(c))
end function csigma_max

!> nuclear norm (norm_nuc_canon: of the dilation, halved)
recursive type(expr) function cnorm_nuc(c) result(e)
type(cexpr), intent(in) :: c
e = norm_nuc(dilate(c))
if (c%im /= 0) e = e/2.0_dp
end function cnorm_nuc

!> log det of a Hermitian positive definite matrix (norm_nuc_canon: halved)
recursive type(expr) function clog_det(c) result(e)
type(cexpr), intent(in) :: c
e = log_det(dilate(c))
if (c%im /= 0) e = e/2.0_dp
end function clog_det

!> von Neumann entropy of a Hermitian psd matrix (von_neumann_entr_canon: halved)
recursive type(expr) function cvon_neumann_entr(c, quad_approx) result(e)
type(cexpr), intent(in) :: c
integer, intent(in), optional :: quad_approx(2)
e = von_neumann_entr(dilate(c), quad_approx)
if (c%im /= 0) e = e/2.0_dp
end function cvon_neumann_entr

!> trace(x^H P^-1 x) (matrix_frac_canon): [re x; im x] with the dilation of P (no wrap)
recursive type(expr) function cmatrix_frac(x, p) result(e)
type(cexpr), intent(in) :: x, p
type(expr) :: r, i
r = re_or_zero(p)
i = im_or_zero(p)
e = matrix_frac(vstack([re_or_zero(x), im_or_zero(x)]), bmat(reshape([r, i, -i, r], [2, 2])))
end function cmatrix_frac

! ================================ operators of mixed types ==============================

recursive type(cexpr) function cadd_ce(a, b) result(r)
type(cexpr), intent(in) :: a
type(expr), intent(in) :: b
r = cadd_cc(a, as_cexpr(b))
end function cadd_ce

recursive type(cexpr) function cadd_ec(a, b) result(r)
type(expr), intent(in) :: a
type(cexpr), intent(in) :: b
r = cadd_cc(as_cexpr(a), b)
end function cadd_ec

recursive type(cexpr) function cadd_cz0(a, b) result(r)
type(cexpr), intent(in) :: a
complex(kind=dp), intent(in) :: b
r = cadd_cc(a, cconstant(b))
end function cadd_cz0

recursive type(cexpr) function cadd_z0c(a, b) result(r)
complex(kind=dp), intent(in) :: a
type(cexpr), intent(in) :: b
r = cadd_cc(cconstant(a), b)
end function cadd_z0c

recursive type(cexpr) function cadd_cz1(a, b) result(r)
type(cexpr), intent(in) :: a
complex(kind=dp), intent(in) :: b(:)
r = cadd_cc(a, cconstant(b))
end function cadd_cz1

recursive type(cexpr) function cadd_z1c(a, b) result(r)
complex(kind=dp), intent(in) :: a(:)
type(cexpr), intent(in) :: b
r = cadd_cc(cconstant(a), b)
end function cadd_z1c

recursive type(cexpr) function cadd_cz2(a, b) result(r)
type(cexpr), intent(in) :: a
complex(kind=dp), intent(in) :: b(:, :)
r = cadd_cc(a, cconstant(b))
end function cadd_cz2

recursive type(cexpr) function cadd_z2c(a, b) result(r)
complex(kind=dp), intent(in) :: a(:, :)
type(cexpr), intent(in) :: b
r = cadd_cc(cconstant(a), b)
end function cadd_z2c

recursive type(cexpr) function cadd_cr0(a, b) result(r)
type(cexpr), intent(in) :: a
real(kind=dp), intent(in) :: b
r = cadd_cc(a, cconstant(b))
end function cadd_cr0

recursive type(cexpr) function cadd_r0c(a, b) result(r)
real(kind=dp), intent(in) :: a
type(cexpr), intent(in) :: b
r = cadd_cc(cconstant(a), b)
end function cadd_r0c

recursive type(cexpr) function cadd_cr1(a, b) result(r)
type(cexpr), intent(in) :: a
real(kind=dp), intent(in) :: b(:)
r = cadd_cc(a, cconstant(b))
end function cadd_cr1

recursive type(cexpr) function cadd_r1c(a, b) result(r)
real(kind=dp), intent(in) :: a(:)
type(cexpr), intent(in) :: b
r = cadd_cc(cconstant(a), b)
end function cadd_r1c

recursive type(cexpr) function cadd_cr2(a, b) result(r)
type(cexpr), intent(in) :: a
real(kind=dp), intent(in) :: b(:, :)
r = cadd_cc(a, cconstant(b))
end function cadd_cr2

recursive type(cexpr) function cadd_r2c(a, b) result(r)
real(kind=dp), intent(in) :: a(:, :)
type(cexpr), intent(in) :: b
r = cadd_cc(cconstant(a), b)
end function cadd_r2c

recursive type(cexpr) function cadd_ez0(a, b) result(r)
type(expr), intent(in) :: a
complex(kind=dp), intent(in) :: b
r = cadd_cc(as_cexpr(a), cconstant(b))
end function cadd_ez0

recursive type(cexpr) function cadd_z0e(a, b) result(r)
complex(kind=dp), intent(in) :: a
type(expr), intent(in) :: b
r = cadd_cc(cconstant(a), as_cexpr(b))
end function cadd_z0e

recursive type(cexpr) function cadd_ez1(a, b) result(r)
type(expr), intent(in) :: a
complex(kind=dp), intent(in) :: b(:)
r = cadd_cc(as_cexpr(a), cconstant(b))
end function cadd_ez1

recursive type(cexpr) function cadd_z1e(a, b) result(r)
complex(kind=dp), intent(in) :: a(:)
type(expr), intent(in) :: b
r = cadd_cc(cconstant(a), as_cexpr(b))
end function cadd_z1e

recursive type(cexpr) function cadd_ez2(a, b) result(r)
type(expr), intent(in) :: a
complex(kind=dp), intent(in) :: b(:, :)
r = cadd_cc(as_cexpr(a), cconstant(b))
end function cadd_ez2

recursive type(cexpr) function cadd_z2e(a, b) result(r)
complex(kind=dp), intent(in) :: a(:, :)
type(expr), intent(in) :: b
r = cadd_cc(cconstant(a), as_cexpr(b))
end function cadd_z2e

recursive type(cexpr) function csub_ce(a, b) result(r)
type(cexpr), intent(in) :: a
type(expr), intent(in) :: b
r = csub_cc(a, as_cexpr(b))
end function csub_ce

recursive type(cexpr) function csub_ec(a, b) result(r)
type(expr), intent(in) :: a
type(cexpr), intent(in) :: b
r = csub_cc(as_cexpr(a), b)
end function csub_ec

recursive type(cexpr) function csub_cz0(a, b) result(r)
type(cexpr), intent(in) :: a
complex(kind=dp), intent(in) :: b
r = csub_cc(a, cconstant(b))
end function csub_cz0

recursive type(cexpr) function csub_z0c(a, b) result(r)
complex(kind=dp), intent(in) :: a
type(cexpr), intent(in) :: b
r = csub_cc(cconstant(a), b)
end function csub_z0c

recursive type(cexpr) function csub_cz1(a, b) result(r)
type(cexpr), intent(in) :: a
complex(kind=dp), intent(in) :: b(:)
r = csub_cc(a, cconstant(b))
end function csub_cz1

recursive type(cexpr) function csub_z1c(a, b) result(r)
complex(kind=dp), intent(in) :: a(:)
type(cexpr), intent(in) :: b
r = csub_cc(cconstant(a), b)
end function csub_z1c

recursive type(cexpr) function csub_cz2(a, b) result(r)
type(cexpr), intent(in) :: a
complex(kind=dp), intent(in) :: b(:, :)
r = csub_cc(a, cconstant(b))
end function csub_cz2

recursive type(cexpr) function csub_z2c(a, b) result(r)
complex(kind=dp), intent(in) :: a(:, :)
type(cexpr), intent(in) :: b
r = csub_cc(cconstant(a), b)
end function csub_z2c

recursive type(cexpr) function csub_cr0(a, b) result(r)
type(cexpr), intent(in) :: a
real(kind=dp), intent(in) :: b
r = csub_cc(a, cconstant(b))
end function csub_cr0

recursive type(cexpr) function csub_r0c(a, b) result(r)
real(kind=dp), intent(in) :: a
type(cexpr), intent(in) :: b
r = csub_cc(cconstant(a), b)
end function csub_r0c

recursive type(cexpr) function csub_cr1(a, b) result(r)
type(cexpr), intent(in) :: a
real(kind=dp), intent(in) :: b(:)
r = csub_cc(a, cconstant(b))
end function csub_cr1

recursive type(cexpr) function csub_r1c(a, b) result(r)
real(kind=dp), intent(in) :: a(:)
type(cexpr), intent(in) :: b
r = csub_cc(cconstant(a), b)
end function csub_r1c

recursive type(cexpr) function csub_cr2(a, b) result(r)
type(cexpr), intent(in) :: a
real(kind=dp), intent(in) :: b(:, :)
r = csub_cc(a, cconstant(b))
end function csub_cr2

recursive type(cexpr) function csub_r2c(a, b) result(r)
real(kind=dp), intent(in) :: a(:, :)
type(cexpr), intent(in) :: b
r = csub_cc(cconstant(a), b)
end function csub_r2c

recursive type(cexpr) function csub_ez0(a, b) result(r)
type(expr), intent(in) :: a
complex(kind=dp), intent(in) :: b
r = csub_cc(as_cexpr(a), cconstant(b))
end function csub_ez0

recursive type(cexpr) function csub_z0e(a, b) result(r)
complex(kind=dp), intent(in) :: a
type(expr), intent(in) :: b
r = csub_cc(cconstant(a), as_cexpr(b))
end function csub_z0e

recursive type(cexpr) function csub_ez1(a, b) result(r)
type(expr), intent(in) :: a
complex(kind=dp), intent(in) :: b(:)
r = csub_cc(as_cexpr(a), cconstant(b))
end function csub_ez1

recursive type(cexpr) function csub_z1e(a, b) result(r)
complex(kind=dp), intent(in) :: a(:)
type(expr), intent(in) :: b
r = csub_cc(cconstant(a), as_cexpr(b))
end function csub_z1e

recursive type(cexpr) function csub_ez2(a, b) result(r)
type(expr), intent(in) :: a
complex(kind=dp), intent(in) :: b(:, :)
r = csub_cc(as_cexpr(a), cconstant(b))
end function csub_ez2

recursive type(cexpr) function csub_z2e(a, b) result(r)
complex(kind=dp), intent(in) :: a(:, :)
type(expr), intent(in) :: b
r = csub_cc(cconstant(a), as_cexpr(b))
end function csub_z2e

recursive type(cexpr) function cmul_ce(a, b) result(r)
type(cexpr), intent(in) :: a
type(expr), intent(in) :: b
r = cmultiply_cc(a, as_cexpr(b))
end function cmul_ce

recursive type(cexpr) function cmul_ec(a, b) result(r)
type(expr), intent(in) :: a
type(cexpr), intent(in) :: b
r = cmultiply_cc(as_cexpr(a), b)
end function cmul_ec

recursive type(cexpr) function cmul_cz0(a, b) result(r)
type(cexpr), intent(in) :: a
complex(kind=dp), intent(in) :: b
r = cmultiply_cc(a, cconstant(b))
end function cmul_cz0

recursive type(cexpr) function cmul_z0c(a, b) result(r)
complex(kind=dp), intent(in) :: a
type(cexpr), intent(in) :: b
r = cmultiply_cc(cconstant(a), b)
end function cmul_z0c

recursive type(cexpr) function cmul_cz1(a, b) result(r)
type(cexpr), intent(in) :: a
complex(kind=dp), intent(in) :: b(:)
r = cmultiply_cc(a, cconstant(b))
end function cmul_cz1

recursive type(cexpr) function cmul_z1c(a, b) result(r)
complex(kind=dp), intent(in) :: a(:)
type(cexpr), intent(in) :: b
r = cmultiply_cc(cconstant(a), b)
end function cmul_z1c

recursive type(cexpr) function cmul_cz2(a, b) result(r)
type(cexpr), intent(in) :: a
complex(kind=dp), intent(in) :: b(:, :)
r = cmultiply_cc(a, cconstant(b))
end function cmul_cz2

recursive type(cexpr) function cmul_z2c(a, b) result(r)
complex(kind=dp), intent(in) :: a(:, :)
type(cexpr), intent(in) :: b
r = cmultiply_cc(cconstant(a), b)
end function cmul_z2c

recursive type(cexpr) function cmul_cr0(a, b) result(r)
type(cexpr), intent(in) :: a
real(kind=dp), intent(in) :: b
r = cmultiply_cc(a, cconstant(b))
end function cmul_cr0

recursive type(cexpr) function cmul_r0c(a, b) result(r)
real(kind=dp), intent(in) :: a
type(cexpr), intent(in) :: b
r = cmultiply_cc(cconstant(a), b)
end function cmul_r0c

recursive type(cexpr) function cmul_cr1(a, b) result(r)
type(cexpr), intent(in) :: a
real(kind=dp), intent(in) :: b(:)
r = cmultiply_cc(a, cconstant(b))
end function cmul_cr1

recursive type(cexpr) function cmul_r1c(a, b) result(r)
real(kind=dp), intent(in) :: a(:)
type(cexpr), intent(in) :: b
r = cmultiply_cc(cconstant(a), b)
end function cmul_r1c

recursive type(cexpr) function cmul_cr2(a, b) result(r)
type(cexpr), intent(in) :: a
real(kind=dp), intent(in) :: b(:, :)
r = cmultiply_cc(a, cconstant(b))
end function cmul_cr2

recursive type(cexpr) function cmul_r2c(a, b) result(r)
real(kind=dp), intent(in) :: a(:, :)
type(cexpr), intent(in) :: b
r = cmultiply_cc(cconstant(a), b)
end function cmul_r2c

recursive type(cexpr) function cmul_ez0(a, b) result(r)
type(expr), intent(in) :: a
complex(kind=dp), intent(in) :: b
r = cmultiply_cc(as_cexpr(a), cconstant(b))
end function cmul_ez0

recursive type(cexpr) function cmul_z0e(a, b) result(r)
complex(kind=dp), intent(in) :: a
type(expr), intent(in) :: b
r = cmultiply_cc(cconstant(a), as_cexpr(b))
end function cmul_z0e

recursive type(cexpr) function cmul_ez1(a, b) result(r)
type(expr), intent(in) :: a
complex(kind=dp), intent(in) :: b(:)
r = cmultiply_cc(as_cexpr(a), cconstant(b))
end function cmul_ez1

recursive type(cexpr) function cmul_z1e(a, b) result(r)
complex(kind=dp), intent(in) :: a(:)
type(expr), intent(in) :: b
r = cmultiply_cc(cconstant(a), as_cexpr(b))
end function cmul_z1e

recursive type(cexpr) function cmul_ez2(a, b) result(r)
type(expr), intent(in) :: a
complex(kind=dp), intent(in) :: b(:, :)
r = cmultiply_cc(as_cexpr(a), cconstant(b))
end function cmul_ez2

recursive type(cexpr) function cmul_z2e(a, b) result(r)
complex(kind=dp), intent(in) :: a(:, :)
type(expr), intent(in) :: b
r = cmultiply_cc(cconstant(a), as_cexpr(b))
end function cmul_z2e

recursive type(cexpr) function cmm_ce(a, b) result(r)
type(cexpr), intent(in) :: a
type(expr), intent(in) :: b
r = cmatmul_cc(a, as_cexpr(b))
end function cmm_ce

recursive type(cexpr) function cmm_ec(a, b) result(r)
type(expr), intent(in) :: a
type(cexpr), intent(in) :: b
r = cmatmul_cc(as_cexpr(a), b)
end function cmm_ec

recursive type(cexpr) function cmm_cz0(a, b) result(r)
type(cexpr), intent(in) :: a
complex(kind=dp), intent(in) :: b
r = cmatmul_cc(a, cconstant(b))
end function cmm_cz0

recursive type(cexpr) function cmm_z0c(a, b) result(r)
complex(kind=dp), intent(in) :: a
type(cexpr), intent(in) :: b
r = cmatmul_cc(cconstant(a), b)
end function cmm_z0c

recursive type(cexpr) function cmm_cz1(a, b) result(r)
type(cexpr), intent(in) :: a
complex(kind=dp), intent(in) :: b(:)
r = cmatmul_cc(a, cconstant(b))
end function cmm_cz1

recursive type(cexpr) function cmm_z1c(a, b) result(r)
complex(kind=dp), intent(in) :: a(:)
type(cexpr), intent(in) :: b
r = cmatmul_cc(cconstant(reshape(a, [1, size(a)])), b)
end function cmm_z1c

recursive type(cexpr) function cmm_cz2(a, b) result(r)
type(cexpr), intent(in) :: a
complex(kind=dp), intent(in) :: b(:, :)
r = cmatmul_cc(a, cconstant(b))
end function cmm_cz2

recursive type(cexpr) function cmm_z2c(a, b) result(r)
complex(kind=dp), intent(in) :: a(:, :)
type(cexpr), intent(in) :: b
r = cmatmul_cc(cconstant(a), b)
end function cmm_z2c

recursive type(cexpr) function cmm_cr0(a, b) result(r)
type(cexpr), intent(in) :: a
real(kind=dp), intent(in) :: b
r = cmatmul_cc(a, cconstant(b))
end function cmm_cr0

recursive type(cexpr) function cmm_r0c(a, b) result(r)
real(kind=dp), intent(in) :: a
type(cexpr), intent(in) :: b
r = cmatmul_cc(cconstant(a), b)
end function cmm_r0c

recursive type(cexpr) function cmm_cr1(a, b) result(r)
type(cexpr), intent(in) :: a
real(kind=dp), intent(in) :: b(:)
r = cmatmul_cc(a, cconstant(b))
end function cmm_cr1

recursive type(cexpr) function cmm_r1c(a, b) result(r)
real(kind=dp), intent(in) :: a(:)
type(cexpr), intent(in) :: b
r = cmatmul_cc(cconstant(reshape(a, [1, size(a)])), b)
end function cmm_r1c

recursive type(cexpr) function cmm_cr2(a, b) result(r)
type(cexpr), intent(in) :: a
real(kind=dp), intent(in) :: b(:, :)
r = cmatmul_cc(a, cconstant(b))
end function cmm_cr2

recursive type(cexpr) function cmm_r2c(a, b) result(r)
real(kind=dp), intent(in) :: a(:, :)
type(cexpr), intent(in) :: b
r = cmatmul_cc(cconstant(a), b)
end function cmm_r2c

recursive type(cexpr) function cmm_ez0(a, b) result(r)
type(expr), intent(in) :: a
complex(kind=dp), intent(in) :: b
r = cmatmul_cc(as_cexpr(a), cconstant(b))
end function cmm_ez0

recursive type(cexpr) function cmm_z0e(a, b) result(r)
complex(kind=dp), intent(in) :: a
type(expr), intent(in) :: b
r = cmatmul_cc(cconstant(a), as_cexpr(b))
end function cmm_z0e

recursive type(cexpr) function cmm_ez1(a, b) result(r)
type(expr), intent(in) :: a
complex(kind=dp), intent(in) :: b(:)
r = cmatmul_cc(as_cexpr(a), cconstant(b))
end function cmm_ez1

recursive type(cexpr) function cmm_z1e(a, b) result(r)
complex(kind=dp), intent(in) :: a(:)
type(expr), intent(in) :: b
r = cmatmul_cc(cconstant(reshape(a, [1, size(a)])), as_cexpr(b))
end function cmm_z1e

recursive type(cexpr) function cmm_ez2(a, b) result(r)
type(expr), intent(in) :: a
complex(kind=dp), intent(in) :: b(:, :)
r = cmatmul_cc(as_cexpr(a), cconstant(b))
end function cmm_ez2

recursive type(cexpr) function cmm_z2e(a, b) result(r)
complex(kind=dp), intent(in) :: a(:, :)
type(expr), intent(in) :: b
r = cmatmul_cc(cconstant(a), as_cexpr(b))
end function cmm_z2e

recursive type(cconstraint) function ceq_ce(a, b) result(r)
type(cexpr), intent(in) :: a
type(expr), intent(in) :: b
r = cequality_cc(a, as_cexpr(b))
end function ceq_ce

recursive type(cconstraint) function ceq_ec(a, b) result(r)
type(expr), intent(in) :: a
type(cexpr), intent(in) :: b
r = cequality_cc(as_cexpr(a), b)
end function ceq_ec

recursive type(cconstraint) function ceq_cz0(a, b) result(r)
type(cexpr), intent(in) :: a
complex(kind=dp), intent(in) :: b
r = cequality_cc(a, cconstant(b))
end function ceq_cz0

recursive type(cconstraint) function ceq_z0c(a, b) result(r)
complex(kind=dp), intent(in) :: a
type(cexpr), intent(in) :: b
r = cequality_cc(b, cconstant(a))
end function ceq_z0c

recursive type(cconstraint) function ceq_cz1(a, b) result(r)
type(cexpr), intent(in) :: a
complex(kind=dp), intent(in) :: b(:)
r = cequality_cc(a, cconstant(b))
end function ceq_cz1

recursive type(cconstraint) function ceq_z1c(a, b) result(r)
complex(kind=dp), intent(in) :: a(:)
type(cexpr), intent(in) :: b
r = cequality_cc(b, cconstant(a))
end function ceq_z1c

recursive type(cconstraint) function ceq_cz2(a, b) result(r)
type(cexpr), intent(in) :: a
complex(kind=dp), intent(in) :: b(:, :)
r = cequality_cc(a, cconstant(b))
end function ceq_cz2

recursive type(cconstraint) function ceq_z2c(a, b) result(r)
complex(kind=dp), intent(in) :: a(:, :)
type(cexpr), intent(in) :: b
r = cequality_cc(b, cconstant(a))
end function ceq_z2c

recursive type(cconstraint) function ceq_cr0(a, b) result(r)
type(cexpr), intent(in) :: a
real(kind=dp), intent(in) :: b
r = cequality_cc(a, cconstant(b))
end function ceq_cr0

recursive type(cconstraint) function ceq_r0c(a, b) result(r)
real(kind=dp), intent(in) :: a
type(cexpr), intent(in) :: b
r = cequality_cc(b, cconstant(a))
end function ceq_r0c

recursive type(cconstraint) function ceq_cr1(a, b) result(r)
type(cexpr), intent(in) :: a
real(kind=dp), intent(in) :: b(:)
r = cequality_cc(a, cconstant(b))
end function ceq_cr1

recursive type(cconstraint) function ceq_r1c(a, b) result(r)
real(kind=dp), intent(in) :: a(:)
type(cexpr), intent(in) :: b
r = cequality_cc(b, cconstant(a))
end function ceq_r1c

recursive type(cconstraint) function ceq_cr2(a, b) result(r)
type(cexpr), intent(in) :: a
real(kind=dp), intent(in) :: b(:, :)
r = cequality_cc(a, cconstant(b))
end function ceq_cr2

recursive type(cconstraint) function ceq_r2c(a, b) result(r)
real(kind=dp), intent(in) :: a(:, :)
type(cexpr), intent(in) :: b
r = cequality_cc(b, cconstant(a))
end function ceq_r2c

recursive type(cconstraint) function ceq_ez0(a, b) result(r)
type(expr), intent(in) :: a
complex(kind=dp), intent(in) :: b
r = cequality_cc(as_cexpr(a), cconstant(b))
end function ceq_ez0

recursive type(cconstraint) function ceq_z0e(a, b) result(r)
complex(kind=dp), intent(in) :: a
type(expr), intent(in) :: b
r = cequality_cc(as_cexpr(b), cconstant(a))
end function ceq_z0e

recursive type(cconstraint) function ceq_ez1(a, b) result(r)
type(expr), intent(in) :: a
complex(kind=dp), intent(in) :: b(:)
r = cequality_cc(as_cexpr(a), cconstant(b))
end function ceq_ez1

recursive type(cconstraint) function ceq_z1e(a, b) result(r)
complex(kind=dp), intent(in) :: a(:)
type(expr), intent(in) :: b
r = cequality_cc(as_cexpr(b), cconstant(a))
end function ceq_z1e

recursive type(cconstraint) function ceq_ez2(a, b) result(r)
type(expr), intent(in) :: a
complex(kind=dp), intent(in) :: b(:, :)
r = cequality_cc(as_cexpr(a), cconstant(b))
end function ceq_ez2

recursive type(cconstraint) function ceq_z2e(a, b) result(r)
complex(kind=dp), intent(in) :: a(:, :)
type(expr), intent(in) :: b
r = cequality_cc(as_cexpr(b), cconstant(a))
end function ceq_z2e

end module cvf_complex
