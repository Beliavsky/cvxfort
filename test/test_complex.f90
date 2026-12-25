!> Tests of complex expressions and problems (cvf_complex) against cvxpy 1.9.4 with CLARABEL
!> (tools/ref_complex.py): values and real/imag/complex/Hermitian flags of complex
!> expressions on fixed data, the stuffed problem data of get_problem_data (cvxpy's
!> Complex2Real followed by the conic chain) and the solutions: complex variable values and
!> complex dual values.  Uses the umbrella module, which also checks that the generic names
!> of cvf_complex merge with those of the core.
program test_complex
use cvxfort
use cvf_sparse, only: csc_to_dense
use cvf_test_utils, only: load_reference, ref, ref_matrix, check, check_true, finish_tests
implicit none
real(kind=dp), parameter :: dtol = 1.0e-10_dp, stol = 2.0e-6_dp, etol = 1.0e-12_dp

call load_reference('test/reference_complex.txt')
call test_expressions()
call test_cls()
call test_cmn()
call test_cph()
call test_cpsd()
call test_cpe()
call test_cqf()
call test_cpar()
call test_csoc()
call test_hermitian_atoms()
call test_clmax()
call test_cldet()
call test_cnuc()
call finish_tests('test_complex')

contains

!> complex reference data <name>_re, <name>_im as an (m x n) array
function zref(name, m, n) result(z)
character(len=*), intent(in) :: name
integer, intent(in) :: m, n
complex(kind=dp), allocatable :: z(:, :)
z = cmplx(reshape(ref(name//'_re'), [m, n]), reshape(ref(name//'_im'), [m, n]), kind=dp)
end function zref

function zref1(name, n) result(z)
character(len=*), intent(in) :: name
integer, intent(in) :: n
complex(kind=dp), allocatable :: z(:)
z = cmplx(ref(name//'_re'), ref(name//'_im'), kind=dp)
if (size(z) /= n) call check_true(name//' size', .false.)
end function zref1

subroutine check_c(name, z, tol)
character(len=*), intent(in) :: name
complex(kind=dp), intent(in) :: z(:)
real(kind=dp), intent(in) :: tol
call check(name//' re', real(z, dp), atol=tol, rtol=tol, expected=ref(name//'_re'))
call check(name//' im', aimag(z), atol=tol, rtol=tol, expected=ref(name//'_im'))
end subroutine check_c

subroutine check_flags(name, c)
character(len=*), intent(in) :: name
type(cexpr), intent(in) :: c
real(kind=dp) :: f(4)
f = merge(1.0_dp, 0.0_dp, [c%is_real(), c%is_imag(), c%is_complex(), c%is_hermitian()])
call check(name//' flags', f, atol=0.1_dp, rtol=0.0_dp, expected=ref(name//'_flags'))
end subroutine check_flags

subroutine expr_c(name, c)
character(len=*), intent(in) :: name
type(cexpr), intent(in) :: c
call check_c('e_'//name, c%value_vec(), etol)
call check_flags('e_'//name, c)
end subroutine expr_c

subroutine expr_r(name, e)
character(len=*), intent(in) :: name
type(expr), intent(in) :: e
call expr_c(name, as_cexpr(e))
end subroutine expr_r

!> compare the problem data, solve, compare the solution
subroutine run(name, prob, vars, cons, sol_tol, inaccurate_ok)
character(len=*), intent(in) :: name
type(problem), intent(inout) :: prob
type(cexpr), intent(in) :: vars(:)
type(cconstraint), intent(in) :: cons(:)
real(kind=dp), intent(in), optional :: sol_tol
logical, intent(in), optional :: inaccurate_ok !< also accept optimal_inaccurate
logical :: status_ok
real(kind=dp) :: st
type(problem_data) :: data
real(kind=dp), allocatable :: dims(:), cf(:), a(:, :), p(:, :)
integer :: n, m, k
call prob%get_problem_data(data)
dims = ref(name//'_dims')
n = nint(dims(1))
m = nint(dims(2))
call check_true(name//' dims', size(data%q) == n .and. size(data%b) == m)
if (size(data%q) /= n .or. size(data%b) /= m) then
   write (*, '(a,4i5)') '   got n, m / expected: ', size(data%q), size(data%b), n, m
else
   a = csc_to_dense(data%a)
   call check(name//' A', reshape(transpose(a), [m*n]), atol=dtol, rtol=dtol, &
      expected=reshape(transpose(ref_matrix(name//'_A', n)), [m*n]))
   call check(name//' b', data%b, atol=dtol, rtol=dtol, expected=ref(name//'_b'))
   call check(name//' q', data%q, atol=dtol, rtol=dtol, expected=ref(name//'_q'))
   p = csc_to_dense(data%p)
   call check(name//' P', reshape(p, [n*n]), atol=dtol, rtol=dtol, &
      expected=reshape(ref_matrix(name//'_P', n), [n*n]))
   call check(name//' offset', [data%offset], atol=dtol, rtol=dtol, &
      expected=ref(name//'_offset'))
   cf = ref(name//'_cones')
   call check_true(name//' number of cones', size(data%cones) == size(cf)/3)
   if (size(data%cones) == size(cf)/3) then
      do k = 1, size(data%cones)
         call check_true(name//' cone', data%cones(k)%kind == nint(cf(3*k - 2)) .and. &
            (data%cones(k)%dim == nint(cf(3*k - 1)) .or. data%cones(k)%kind == 4))
      end do
   end if
end if
st = stol
if (present(sol_tol)) st = sol_tol
call prob%solve()
status_ok = prob%status == 'optimal'
if (present(inaccurate_ok)) then
   if (inaccurate_ok) status_ok = status_ok .or. prob%status == 'optimal_inaccurate'
end if
call check_true(name//' status '//prob%status, status_ok)
call check(name//' value', [prob%value], atol=stol, rtol=stol, expected=ref(name//'_value'))
do k = 1, size(vars)
   call check_c(name//'_x'//itoa(k), vars(k)%value_vec(), st)
end do
do k = 1, size(cons)
   call check_c(name//'_d'//itoa(k), cons(k)%dual_vec(), st)
end do
end subroutine run

function itoa(i) result(s)
integer, intent(in) :: i
character(len=:), allocatable :: s
character(len=12) :: buf
write (buf, '(i0)') i
s = trim(buf)
end function itoa

! ---------------------------------------------------------------------------------------

subroutine test_expressions()
type(cexpr) :: z2, z, h, w
complex(kind=dp), allocatable :: zv(:, :), zvec(:), hv(:, :), bv(:, :), pqf(:, :)
zv = zref('Zv', 2, 3)
zvec = zref1('zv', 3)
hv = zref('Hv', 3, 3)
bv = zref('Bv', 3, 2)
pqf = zref('Pqf', 3, 3)
z2 = cvariable(2, 3, name='Z')
z = cvariable(3, name='z')
h = cvariable(3, 3, name='H', hermitian=.true.)
w = cvariable(3, name='w', imag=.true.)
call set_value(z2, zv)
call set_value(z, zvec)
call set_value(h, hv)
call set_value(w, cmplx(0.0_dp, aimag(zvec), kind=dp))
call check_true('leaf flags', z%is_complex() .and. w%is_imag() .and. h%is_hermitian() .and. &
   .not. z2%is_hermitian())
call check('hermitian value', real(reshape(h%value(), [9]), dp), atol=etol, rtol=etol, &
   expected=real(reshape(hv, [9]), dp))
call check('hermitian value im', aimag(reshape(h%value(), [9])), atol=etol, rtol=etol, &
   expected=aimag(reshape(hv, [9])))
call expr_c('conj', conjg(z2))
call expr_c('H', z2%H())
call expr_c('T', transpose(z2))
call expr_r('real', real(z2))
call expr_r('imag', aimag(z2))
call expr_c('matmul', z2 .mm. bv)
call expr_c('mul', transpose(bv)*z2)
call expr_c('div', z2/(1.0_dp, 2.0_dp))
call expr_c('sum', sum(z2, dim=1))
call expr_c('trace', ctrace(h))
call expr_c('traceZB', ctrace(z2 .mm. bv))
call expr_c('kron', kron(cconstant(bv(1:2, :)), cslice(z2, 1, 2, 1, 1)))
call expr_c('diag', cdiag(h))
call expr_r('abs', abs(z2))
call expr_r('absw', abs(w))
call expr_r('norm2', norm(z, 2.0_dp))
call expr_r('norm1', cnorm1(z))
call expr_r('normi', cnorm_inf(z))
call expr_r('ssq', csum_squares(z2))
call expr_r('qf', quad_form(z, pqf))
call expr_c('HH', h + h%H())
call expr_c('idx', cslice(z2, 2, 2, 1, 2))
call expr_c('hstack', chstack([z2, cconstant(transpose(bv))]))
call expr_c('w2', w*w)
call expr_r('rH', real(h))
end subroutine test_expressions

!> complex least squares (QP path): minimize sum_squares(A x - b)
subroutine test_cls()
type(cexpr) :: x
type(problem) :: prob
type(cconstraint) :: none(0)
complex(kind=dp), allocatable :: a(:, :), b(:)
a = zref('cls_in_A', 4, 3)
b = zref1('cls_in_b', 4)
x = cvariable(3)
prob = problem(minimize(csum_squares((a .mm. x) - b)))
call run('cls', prob, [x], none)
end subroutine test_cls

!> minimum-norm solution of A x = b, with the complex equality dual
subroutine test_cmn()
type(cexpr) :: x
type(cconstraint) :: c
type(problem) :: prob
complex(kind=dp), allocatable :: a(:, :), b(:)
a = zref('cmn_in_A', 2, 4)
b = zref1('cmn_in_b', 2)
x = cvariable(4)
c = (a .mm. x) == b
prob = problem(minimize(norm(x, 2.0_dp)), c%cons)
call run('cmn', prob, [x], [c])
end subroutine test_cmn

!> phase-retrieval-like SOC problem with moduli of complex entries
subroutine test_cph()
type(cexpr) :: z
type(cconstraint) :: c1, c2
type(problem) :: prob
complex(kind=dp), allocatable :: a(:, :), b(:), c(:)
a = zref('cph_in_A', 4, 3)
b = zref1('cph_in_b', 4)
c = zref1('cph_in_c', 3)
z = cvariable(3)
c1 = cconstraint_of(abs((a .mm. z) - b) <= 1.5_dp)
c2 = cconstraint_of(abs(z) <= 2.0_dp)
prob = problem(maximize(real(sum(conjg(c)*z))), [c1%cons, c2%cons])
call run('cph', prob, [z], [c1, c2])
end subroutine test_cph

!> minimize trace(X) subject to X >> A, X Hermitian
subroutine test_cpsd()
type(cexpr) :: x
type(cconstraint) :: c
type(problem) :: prob
complex(kind=dp), allocatable :: a(:, :)
a = zref('cpsd_in_A', 3, 3)
x = cvariable(3, 3, hermitian=.true.)
c = psd(x, cconstant(a))
prob = problem(minimize(real(ctrace(x))), c%cons)
call run('cpsd', prob, [x], [c])
end subroutine test_cpsd

!> minimize re trace(C X) subject to X >> 0, trace(X) == 1, X(1, 2) == 0.1 + 0.05i
subroutine test_cpe()
type(cexpr) :: x
type(cconstraint) :: c1, c2, c3
type(problem) :: prob
complex(kind=dp), allocatable :: cm(:, :)
cm = zref('cpe_in_C', 3, 3)
x = cvariable(3, 3, hermitian=.true.)
c1 = psd(x, cconstant(0.0_dp))
c2 = ctrace(x) == 1.0_dp
c3 = index(x, 1, 2) == (0.1_dp, 0.05_dp)
prob = problem(minimize(real(ctrace(cm .mm. x))), [c1%cons, c2%cons, c3%cons])
call run('cpe', prob, [x], [c1, c2, c3])
end subroutine test_cpe

!> quad_form with a Hermitian P and a complex equality
subroutine test_cqf()
type(cexpr) :: x
type(cconstraint) :: c
type(problem) :: prob
complex(kind=dp), allocatable :: p(:, :), q(:)
p = zref('cqf_in_P', 3, 3)
q = zref1('cqf_in_q', 3)
x = cvariable(3)
c = sum(x) == (1.0_dp, 1.0_dp)
prob = problem(minimize(quad_form(x, p) - real(conjg(q) .mm. x)), c%cons)
call run('cqf', prob, [x], [c])
end subroutine test_cqf

!> an imaginary variable and a complex parameter (DPP re-solve)
subroutine test_cpar()
type(cexpr) :: x, y, bp
type(cconstraint) :: c1, c2
type(problem) :: prob
complex(kind=dp), allocatable :: a(:, :)
a = zref('cpar_in_A', 3, 2)
bp = cparameter(3, name='bp')
x = cvariable(2)
y = cvariable(3, imag=.true.)
c1 = cconstraint_of(aimag(y) <= 0.3_dp)
c2 = index(y, 1) == (0.0_dp, 0.1_dp)
prob = problem(minimize(csum_squares((a .mm. x) + y - bp)), [c1%cons, c2%cons])
call check_true('cpar dpp', prob%is_dpp())
call set_value(bp, zref1('cpar_in_b1', 3))
call run('cpar', prob, [x, y], [c1, c2])
call set_value(bp, zref1('cpar_in_b2', 3))
call run('cpar2', prob, [x, y], [c1, c2])
end subroutine test_cpar

!> a complex second-order cone constraint and division by a complex scalar
subroutine test_csoc()
type(cexpr) :: x
type(expr) :: t
type(cconstraint) :: c1, c2
type(problem) :: prob
complex(kind=dp), allocatable :: a(:, :), b(:)
a = zref('csoc_in_A', 3, 2)
b = zref1('csoc_in_b', 3)
x = cvariable(2)
t = variable()
c1 = csoc(t, ((a .mm. x) - b)/(2.0_dp, -1.0_dp))
c2 = cconstraint_of(real(index(x, 1)) >= 0.2_dp)
prob = problem(minimize(t + cnorm1(x)), [c1%cons, c2%cons])
call run('csoc', prob, [x, as_cexpr(t)], [c2])
end subroutine test_csoc

!> Hermitian matrix atoms (the PSD atoms on the real dilation) on fixed data
subroutine test_hermitian_atoms()
type(cexpr) :: h, hq, zs, z
h = cvariable(3, 3, hermitian=.true.)
hq = cvariable(3, 3, hermitian=.true.)
zs = cvariable(2, 2)
z = cvariable(3)
call set_value(h, zref('Hv', 3, 3))
call set_value(hq, zref('Pqf', 3, 3))
call set_value(zs, zref('Zsv', 2, 2))
call set_value(z, zref1('zv', 3))
call expr_r('lmax', clambda_max(h))
call expr_r('lmin', clambda_min(h))
call expr_r('lsl', lambda_sum_largest(h, 2.0_dp))
call expr_r('lss', clambda_sum_smallest(h, 2.0_dp))
call expr_r('smax', csigma_max(zs))
call expr_r('nuc', cnorm_nuc(zs))
call expr_r('ldet', clog_det(hq))
call expr_r('vne', cvon_neumann_entr(hq))
call expr_r('mfrac', cmatrix_frac(z, hq))
end subroutine test_hermitian_atoms

!> minimize lambda_max(X) + sum_squares(X - A), X Hermitian
subroutine test_clmax()
type(cexpr) :: x
type(problem) :: prob
type(cconstraint) :: none(0)
x = cvariable(3, 3, hermitian=.true.)
prob = problem(minimize(clambda_max(x) + csum_squares(x - zref('clmax_in_A', 3, 3))))
call run('clmax', prob, [x], none)
end subroutine test_clmax

!> maximize log_det(X) subject to re trace(C X) <= 3, lambda_sum_largest(X, 2) <= 2.5
subroutine test_cldet()
type(cexpr) :: x
type(cconstraint) :: c1, c2
type(problem) :: prob
x = cvariable(3, 3, hermitian=.true.)
c1 = cconstraint_of(real(ctrace(zref('cldet_in_C', 3, 3) .mm. x)) <= 3.0_dp)
c2 = cconstraint_of(lambda_sum_largest(x, 2.0_dp) <= 2.5_dp)
prob = problem(maximize(clog_det(x)), [c1%cons, c2%cons])
! exponential and PSD cones: the solutions agree to about 1e-5
call run('cldet', prob, [x], [c1, c2], sol_tol=1.0e-4_dp)
end subroutine test_cldet

!> minimize normNuc(Z) + sigma_max(Z) + sum_squares(Z - B) - lambda_min(Z + Z^H)
subroutine test_cnuc()
type(cexpr) :: z
type(problem) :: prob
type(cconstraint) :: none(0)
z = cvariable(2, 2)
prob = problem(minimize(cnorm_nuc(z) + csigma_max(z) + csum_squares(z - zref('cnuc_in_B', 2, 2)) &
   - clambda_min(z + z%H())))
! cvxpy's solve ends Solved (its A has no stored zeros, and Clarabel's chordal decomposition,
! not implemented in cvxfort, splits the PSD cones); Clarabel.rs ends AlmostSolved on the
! data solved here, as cvxfort does
call run('cnuc', prob, [z], none, sol_tol=1.0e-4_dp, inaccurate_ok=.true.)
end subroutine test_cnuc

end program test_complex
