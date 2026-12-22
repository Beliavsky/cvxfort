!> Tests of the exponential-cone and PSD atoms (cvf_atoms_exp, cvf_atoms_psd) against cvxpy
!> 1.9.4 with CLARABEL (tools/ref_atoms_exp_psd.py): numeric values, the DCP analysis, the
!> stuffed problem data (A, b, q, P, offset, cones) and the solutions (values, variables,
!> duals) of small problems.
program test_atoms_exp_psd
use cvf_kinds, only: dp
use cvf_sparse, only: csc_to_dense
use cvf_expression
use cvf_atoms_affine
use cvf_constraint
use cvf_atoms_quad
use cvf_atoms_exp
use cvf_atoms_psd
use cvf_problem
use cvf_canon, only: num_canonicalizations
use cvf_test_utils, only: load_reference, ref, ref_matrix, has_ref, check, check_true, &
   finish_tests
implicit none
real(kind=dp), parameter :: dtol = 1.0e-10_dp, stol = 2.0e-6_dp
!> tolerance of the variables and duals of problems with exponential cones (and flat
!> optima): the objective is accurate to the solver tolerance eps, the variables only to
!> about sqrt(eps), and the Fortran Clarabel stops at other iterates than the Python one
!> (e.g. maximize sum(log1p(x)) - c'x at tolerances 1e-10: x(1) = 0.9999946 against the exact
!> 1, objective error 4e-12), so the solutions are compared to 1e-4
real(kind=dp), parameter :: etol = 1.0e-4_dp

call load_reference('test/reference_atoms_exp_psd.txt')
call test_values()
call test_dcp()
call test_exp_problems()
call test_log_problems()
call test_approx_problems()
call test_eig_problems()
call test_matrix_problems()
call test_quantum_problems()
call test_dpp_atoms()
call finish_tests('test_atoms_exp_psd')

contains

!> compare the problem data (A and P when the reference has them), solve, compare the
!> solution with cvxpy's at the default tolerances and at tolerances 1e-10.  The optimal
!> values agree to 2e-6; tol: tolerance of the variables and duals (default 2e-6),
!> tight_dual_tol: of the duals at tight tolerances (default tol)
subroutine run(name, prob, vars, cons, tol, tight_dual_tol)
character(len=*), intent(in) :: name
type(problem), intent(inout) :: prob
type(expr), intent(in) :: vars(:)
type(constraint), intent(in) :: cons(:)
real(kind=dp), intent(in), optional :: tol, tight_dual_tol
real(kind=dp) :: st, dt
type(problem_data) :: data
type(clarabel_settings) :: tight
real(kind=dp), allocatable :: dims(:), cf(:), a(:, :), p(:, :)
integer :: n, m, k
st = stol
if (present(tol)) st = tol
dt = st
if (present(tight_dual_tol)) dt = tight_dual_tol
call prob%get_problem_data(data)
dims = ref(name//'_dims')
n = nint(dims(1))
m = nint(dims(2))
call check_true(name//' dims', size(data%q) == n .and. size(data%b) == m)
if (size(data%q) /= n .or. size(data%b) /= m) then
   write (*, '(a,4i6)') '   got n, m / expected: ', size(data%q), size(data%b), n, m
   return
end if
if (has_ref(name//'_A')) then
   a = csc_to_dense(data%a)
   call check(name//' A', reshape(transpose(a), [m*n]), atol=dtol, rtol=dtol, &
      expected=reshape(transpose(ref_matrix(name//'_A', n)), [m*n]))
   p = csc_to_dense(data%p)
   call check(name//' P', reshape(p, [n*n]), atol=dtol, rtol=dtol, &
      expected=reshape(ref_matrix(name//'_P', n), [n*n]))
end if
call check(name//' b', data%b, atol=dtol, rtol=dtol, expected=ref(name//'_b'))
call check(name//' q', data%q, atol=dtol, rtol=dtol, expected=ref(name//'_q'))
call check(name//' offset', [data%offset], atol=dtol, rtol=dtol, &
   expected=ref(name//'_offset'))
cf = ref(name//'_cones')
call check_true(name//' number of cones', size(data%cones) == size(cf)/3)
if (size(data%cones) == size(cf)/3) then
   do k = 1, size(data%cones)
      call check_true(name//' cone', data%cones(k)%kind == nint(cf(3*k - 2)) .and. &
         cone_dim(data%cones(k)) == nint(cf(3*k - 1)))
   end do
end if
call prob%solve()
call check_true(name//' status '//prob%status, prob%status == 'optimal')
call check(name//' value', [prob%value], atol=stol, rtol=stol, &
   expected=ref(name//'_value'))
do k = 1, size(vars)
   call check(name//' x'//itoa(k), vars(k)%value_vec(), atol=st, rtol=st, &
      expected=ref(name//'_x'//itoa(k)))
end do
do k = 1, size(cons)
   call check(name//' dual'//itoa(k), cons(k)%dual_vec(), atol=st, rtol=st, &
      expected=ref(name//'_d'//itoa(k)))
end do
! tight tolerances: the solutions of both versions approach the exact one
tight%verbose = .false.
tight%tol_gap_abs = 1.0e-10_dp
tight%tol_gap_rel = 1.0e-10_dp
tight%tol_feas = 1.0e-10_dp
tight%max_iter = 500
call prob%solve(settings=tight)
call check_true(name//' tight status '//prob%status, prob%status == 'optimal')
call check(name//' tight value', [prob%value], atol=stol, rtol=stol, &
   expected=ref(name//'_tvalue'))
do k = 1, size(vars)
   call check(name//' tight x'//itoa(k), vars(k)%value_vec(), atol=st, rtol=st, &
      expected=ref(name//'_tx'//itoa(k)))
end do
do k = 1, size(cons)
   call check(name//' tight dual'//itoa(k), cons(k)%dual_vec(), atol=dt, rtol=dt, &
      expected=ref(name//'_td'//itoa(k)))
end do
end subroutine run

integer function cone_dim(c)
use cvf_clarabel, only: cone_spec
type(cone_spec), intent(in) :: c
cone_dim = c%dim
if (c%kind == 4 .or. c%kind == 5) cone_dim = 3
end function cone_dim

function itoa(i) result(s)
integer, intent(in) :: i
character(len=:), allocatable :: s
character(len=12) :: buf
write (buf, '(i0)') i
s = trim(buf)
end function itoa

function eye(n) result(a)
integer, intent(in) :: n
real(kind=dp) :: a(n, n)
integer :: i
a = 0.0_dp
do i = 1, n
   a(i, i) = 1.0_dp
end do
end function eye

function vals(e) result(v)
type(expr), intent(in) :: e
real(kind=dp), allocatable :: v(:)
v = e%value_vec()
end function vals

! ---------------------------------------------------------------------------------------

subroutine test_values()
real(kind=dp), allocatable :: xv(:), yv(:), zv(:), mv(:, :), s(:, :), b(:, :), s2(:, :), &
   y2(:, :), r4(:, :)
type(expr) :: e
xv = ref('in_xv')
yv = ref('in_yv')
zv = ref('in_zv')
mv = ref_matrix('in_Mv', 3)
call check('exp', vals(exp(constant(zv))), expected=ref('val_exp'))
call check('log', vals(log(constant(xv))), expected=ref('val_log'))
call check('entr', vals(entr(constant(xv))), expected=ref('val_entr'))
call check('entr at 0', vals(entr(constant([0.0_dp, 1.0_dp]))), expected=ref('val_entr0'))
call check('kl_div', vals(kl_div(constant(xv), constant(yv))), expected=ref('val_kl_div'))
call check('rel_entr', vals(rel_entr(constant(xv), constant(yv))), &
   expected=ref('val_rel_entr'))
call check('rel_entr scalar', vals(rel_entr(constant(xv), 2.0_dp)), &
   expected=ref('val_rel_entr_s'))
call check('log_sum_exp', vals(log_sum_exp(constant(zv))), expected=ref('val_lse'))
call check('log_sum_exp matrix', vals(log_sum_exp(constant(mv))), expected=ref('val_lse_m'))
call check('log_sum_exp dim 1', vals(log_sum_exp(constant(mv), dim=1)), &
   expected=ref('val_lse_0'))
call check('log_sum_exp dim 2', vals(log_sum_exp(constant(mv), dim=2)), &
   expected=ref('val_lse_1'))
e = log_sum_exp(constant(mv), dim=1, keepdims=.true.)
call check_true('log_sum_exp keepdims shape', e%rows() == 1 .and. e%cols() == 3)
call check('logistic', vals(logistic(constant(zv))), expected=ref('val_logistic'))
call check('log1p', vals(log1p(constant(zv))), expected=ref('val_log1p'))
call check('xexp', vals(xexp(constant(zv))), expected=ref('val_xexp'))
call check('loggamma', vals(loggamma(constant([0.3_dp, 1.0_dp, 2.5_dp, 6.0_dp]))), &
   expected=ref('val_loggamma'))
call check('log_normcdf', vals(log_normcdf(constant([-3.0_dp, -1.2_dp, 0.0_dp, 0.7_dp, &
   2.5_dp]))), expected=ref('val_log_normcdf'))
call check('normcdf', vals(normcdf(constant(zv))), expected=ref('val_normcdf'))

s = ref_matrix('in_S', 3)
b = ref_matrix('in_B', 4)
call check('lambda_max', vals(lambda_max(constant(s))), expected=ref('val_lambda_max'))
call check('lambda_min', vals(lambda_min(constant(s))), expected=ref('val_lambda_min'))
call check('lambda_sum_largest 2', vals(lambda_sum_largest(constant(s), 2)), &
   expected=ref('val_lsl2'))
call check('lambda_sum_largest 1.5', vals(lambda_sum_largest(constant(s), 1.5_dp)), &
   expected=ref('val_lsl15'))
call check('lambda_sum_smallest 2', vals(lambda_sum_smallest(constant(s), 2)), &
   expected=ref('val_lss2'))
call check('sigma_max', vals(sigma_max(constant(b))), expected=ref('val_sigma_max'))
call check('norm_nuc', vals(norm_nuc(constant(b))), expected=ref('val_norm_nuc'))
call check('log_det', vals(log_det(constant(s))), expected=ref('val_log_det'))
call check('matrix_frac', vals(matrix_frac(constant(b), constant(s))), &
   expected=ref('val_matrix_frac'))
call check('tr_inv', vals(tr_inv(constant(s))), expected=ref('val_tr_inv'))
call check('von_neumann_entr', vals(von_neumann_entr(constant(s/(s(1, 1) + s(2, 2) + &
   s(3, 3))))), expected=ref('val_vne'))
s2 = ref_matrix('in_S2', 2)
y2 = ref_matrix('in_Y2', 2)
call check('quantum_rel_entr', vals(quantum_rel_entr(constant(s2), constant(y2))), &
   expected=ref('val_qre'))
r4 = ref_matrix('in_R4', 4)
call check('quantum_cond_entr', vals(quantum_cond_entr(constant(r4), [2, 2])), &
   expected=ref('val_qce'))
call check('partial_trace 0', vals(partial_trace(constant(r4), [2, 2], 0)), &
   expected=ref('val_ptrace0'))
call check('partial_trace 1', vals(partial_trace(constant(r4), [2, 2], 1)), &
   expected=ref('val_ptrace1'))
end subroutine test_values

!> curvature and sign codes as in tools/ref_atoms_exp_psd.py
subroutine dcp(name, e)
character(len=*), intent(in) :: name
type(expr), intent(in) :: e
integer :: cv, sg
if (e%is_constant()) then
   cv = 0
else if (e%is_affine()) then
   cv = 1
else if (e%is_convex()) then
   cv = 2
else if (e%is_concave()) then
   cv = 3
else
   cv = 4
end if
sg = 0
if (e%is_nonneg()) sg = 1
if (e%is_nonpos()) sg = sg + 2
call check('dcp '//name, [real(cv, dp), real(sg, dp)], expected=ref('dcp_'//name))
end subroutine dcp

subroutine test_dcp()
type(expr) :: x, xn, y, xs
x = variable(3)
xn = variable(3, nonneg=.true.)
y = variable(3)
xs = variable(3, 3, symmetric=.true.)
call dcp('exp', exp(x))
call dcp('log', log(x))
call dcp('log_exp', log(exp(x)))
call dcp('exp_log', exp(log(x)))
call dcp('entr', entr(x))
call dcp('kl_div', kl_div(x, y))
call dcp('rel_entr', rel_entr(x, y))
call dcp('rel_entr_log', rel_entr(x, log(y)))
call dcp('lse', log_sum_exp(x))
call dcp('lse_nn', log_sum_exp(xn))
call dcp('logistic', logistic(x))
call dcp('log1p_nn', log1p(xn))
call dcp('xexp', xexp(x))
call dcp('xexp_nn', xexp(xn))
call dcp('loggamma', loggamma(x))
call dcp('loggamma_exp', loggamma(exp(x)))
call dcp('log_normcdf', log_normcdf(x))
call dcp('log_normcdf_log', log_normcdf(log(x)))
call dcp('normcdf', normcdf(x))
call dcp('neg_entr_sum', -sum(entr(x)))
call dcp('lambda_max', lambda_max(xs))
call dcp('lambda_min', lambda_min(xs))
call dcp('lsl', lambda_sum_largest(xs, 2))
call dcp('lss', lambda_sum_smallest(xs, 2))
call dcp('sigma_max', sigma_max(xs))
call dcp('norm_nuc', norm_nuc(xs))
call dcp('log_det', log_det(xs))
call dcp('log_det_neg', -log_det(xs))
call dcp('matrix_frac', matrix_frac(x, xs))
call dcp('tr_inv', tr_inv(xs))
call dcp('vne', von_neumann_entr(xs))
call dcp('lmax_lmax', lambda_max(lambda_max(xs)*eye(2)))
end subroutine test_dcp

subroutine test_exp_problems()
type(expr) :: x, y, w, b0, xm
type(constraint), allocatable :: cons(:)
type(problem) :: prob
real(kind=dp), allocatable :: c(:), a(:, :), bb(:), yd(:), q(:)
! exp
c = ref('expp_in_c')
x = variable(3)
cons = [sum(x) <= 1.0_dp]
prob = problem(minimize(sum(exp(x)) - (c .mm. x)), cons)
call run('expp', prob, [x], cons, tol=etol)
! entropy maximization
a = ref_matrix('entmax_in_A', 5)
bb = ref('entmax_in_b')
x = variable(5)
cons = [matmul(a, x) == bb, sum(x) == 1.0_dp]
prob = problem(maximize(sum(entr(x))), cons)
call run('entmax', prob, [x], cons, tol=etol)
! logistic regression with l2 regularization
a = ref_matrix('logreg_in_X', 2)
yd = ref('logreg_in_y')
w = variable(2)
b0 = variable()
prob = problem(minimize(sum(logistic(-(yd*(matmul(a, w) + b0)))) + 0.1_dp*sum_squares(w)))
call run('logreg', prob, [w, b0], [constraint ::], tol=etol)
! log_sum_exp
a = ref_matrix('lse_in_A', 2)
bb = ref('lse_in_b')
x = variable(2)
cons = [sum(x) == 1.0_dp, x >= -2.0_dp]
prob = problem(minimize(log_sum_exp(matmul(a, x) + bb)), cons)
call run('lse', prob, [x], cons, tol=etol)
a = ref_matrix('lseax_in_C', 2)
xm = variable(3, 2)
cons = [sum(xm) == 1.0_dp, xm >= -3.0_dp]
prob = problem(minimize(sum(log_sum_exp(xm - a, dim=1)) + sum(log_sum_exp(xm, dim=2))), &
   cons)
call run('lseax', prob, [xm], cons, tol=etol)
! KL-divergence projection, relative entropy
q = ref('kl_in_q')
x = variable(4)
cons = [sum(x) == 1.0_dp, matmul(reshape([1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp], [1, 4]), x) &
   == 2.2_dp]
prob = problem(minimize(sum(kl_div(x, q))), cons)
call run('kl', prob, [x], cons, tol=etol)
x = variable(4)
y = variable(4)
cons = [sum(x) == 1.0_dp, index(x, 1) >= 0.4_dp, y == q]
prob = problem(minimize(sum(rel_entr(x, y))), cons)
call run('relent', prob, [x, y], cons, tol=etol)
end subroutine test_exp_problems

subroutine test_log_problems()
type(expr) :: x
type(constraint), allocatable :: cons(:)
type(problem) :: prob
real(kind=dp), allocatable :: c(:)
! water-filling
c = ref('wf_in_alpha')
x = variable(3)
cons = [sum(x) == 1.0_dp, x >= 0.0_dp]
prob = problem(maximize(sum(log(c + x))), cons)
call run('wf', prob, [x], cons, tol=etol)
! log1p
c = ref('l1p_in_c')
x = variable(3)
cons = [x <= 2.0_dp]
prob = problem(maximize(sum(log1p(x)) - (c .mm. x)), cons)
call run('l1p', prob, [x], cons, tol=etol)
! xexp
c = ref('xexp_in_c')
x = variable(3, nonneg=.true.)
prob = problem(minimize(sum(xexp(x)) - (c .mm. x)))
call run('xexp', prob, [x], [constraint ::], tol=etol)
end subroutine test_log_problems

subroutine test_approx_problems()
type(expr) :: x
type(constraint), allocatable :: cons(:)
type(problem) :: prob
! loggamma
x = variable(2)
cons = [sum(x) == 5.0_dp]
prob = problem(minimize(sum(loggamma(x))), cons)
call run('lgam', prob, [x], cons)
! log_normcdf in the objective (quadratic path) and in a constraint (conic path)
x = variable(2)
cons = [sum(x) <= 1.0_dp]
prob = problem(maximize(sum(log_normcdf(x))), cons)
call run('lncdf', prob, [x], cons)
x = variable(2)
cons = [log_normcdf(x) >= -0.5_dp]
prob = problem(minimize(sum(x)), cons)
call run('lncdf2', prob, [x], cons)
end subroutine test_approx_problems

subroutine test_eig_problems()
type(expr) :: x, m, xs, aff
type(constraint), allocatable :: cons(:)
type(problem) :: prob
real(kind=dp), allocatable :: a0(:, :), a1(:, :), a2(:, :)
a0 = ref_matrix('eig_in_A0', 3)
a1 = ref_matrix('eig_in_A1', 3)
a2 = ref_matrix('eig_in_A2', 3)
! maximum eigenvalue
x = variable(2)
aff = a0 + index(x, 1)*a1 + index(x, 2)*a2
cons = [x >= -1.0_dp, x <= 1.0_dp]
prob = problem(minimize(lambda_max(aff)), cons)
call run('lmax', prob, [x], cons)
! minimum eigenvalue
x = variable(2)
aff = a0 + index(x, 1)*a1 + index(x, 2)*a2
cons = [sum(x) == 0.5_dp]
prob = problem(maximize(lambda_min(aff)), cons)
call run('lmin', prob, [x], cons)
! non-symmetric argument (symmetry constraint added)
m = variable(2, 2)
cons = [index(m, 1, 1) == 1.0_dp, index(m, 2, 2) == 2.0_dp, index(m, 1, 2) >= 0.5_dp]
prob = problem(minimize(lambda_max(m)), cons)
call run('lmaxns', prob, [m], cons)
! sums of the largest / smallest eigenvalues
xs = variable(3, 3, symmetric=.true.)
cons = [diag(xs) == [1.0_dp, 2.0_dp, 3.0_dp], index(xs, 1, 2) == 0.5_dp]
prob = problem(minimize(lambda_sum_largest(xs, 2)), cons)
call run('lsl', prob, [xs], cons)
xs = variable(3, 3, symmetric=.true.)
cons = [trace(xs) == 3.0_dp, index(xs, 1, 2) == 0.5_dp, index(xs, 2, 3) == -0.3_dp, psd(xs)]
prob = problem(maximize(lambda_sum_smallest(xs, 1.5_dp)), cons)
call run('lss', prob, [xs], cons)
! largest singular value
a0 = ref_matrix('smax_in_C0', 3)
a1 = ref_matrix('smax_in_C1', 3)
a2 = ref_matrix('smax_in_C2', 3)
x = variable(2)
prob = problem(minimize(sigma_max(a0 + index(x, 1)*a1 + index(x, 2)*a2)))
call run('smax', prob, [x], [constraint ::])
end subroutine test_eig_problems

subroutine test_matrix_problems()
type(expr) :: x, xs, p
type(constraint), allocatable :: cons(:)
type(problem) :: prob
real(kind=dp), allocatable :: mk(:, :), mask(:, :), s(:, :), v(:), pc(:, :)
! nuclear-norm matrix completion
mk = ref_matrix('nuc_in_M', 3)
mask = ref_matrix('nuc_in_mask', 3)
x = variable(3, 3)
cons = [mask*x == mask*mk]
prob = problem(minimize(norm_nuc(x)), cons)
! the dual of the nuclear-norm problem is not unique: at tight tolerances the two solvers
! stop at different duals
call run('nuc', prob, [x], cons, tight_dual_tol=1.0e-2_dp)
! maximum-likelihood inverse covariance with a sparsity constraint
s = ref_matrix('mle_in_S', 3)
xs = variable(3, 3, symmetric=.true.)
cons = [index(xs, 1, 3) == 0.0_dp]
prob = problem(maximize(log_det(xs) - trace(matmul(s, xs))), cons)
call run('mle', prob, [xs], cons, tol=etol)
! matrix_frac with a variable P, a constant P (MatrixFrac) and a numeric P (quad_form)
v = ref('mfrac_in_v')
p = variable(2, 2, symmetric=.true.)
cons = [trace(p) == 1.0_dp, psd(p - 0.1_dp*eye(2))]
prob = problem(minimize(matrix_frac(constant(v), p)), cons)
call run('mfrac', prob, [p], cons)
pc = ref_matrix('mfrac2_in_P', 2)
x = variable(2)
cons = [sum(x) == 1.0_dp]
prob = problem(minimize(matrix_frac(x, constant(pc))), cons)
call run('mfrac2', prob, [x], cons)
x = variable(2)
cons = [sum(x) == 1.0_dp]
prob = problem(minimize(matrix_frac(x, pc)), cons)
call run('mfrac3', prob, [x], cons)
! trace of the inverse
s = ref_matrix('trinv_in_C', 3)
xs = variable(3, 3, symmetric=.true.)
prob = problem(minimize(tr_inv(xs) + trace(matmul(s, xs))))
call run('trinv', prob, [xs], [constraint ::], tol=etol)
end subroutine test_matrix_problems

subroutine test_quantum_problems()
type(expr) :: xs, rho
type(constraint), allocatable :: cons(:)
type(problem) :: prob
real(kind=dp), allocatable :: y2(:, :)
! von Neumann entropy, exact and with the quadrature approximation
xs = variable(3, 3, symmetric=.true.)
cons = [trace(xs) == 1.0_dp, index(xs, 1, 2) == 0.2_dp, index(xs, 2, 3) == -0.1_dp]
prob = problem(maximize(von_neumann_entr(xs)), cons)
call run('vne', prob, [xs], cons, tol=etol)
xs = variable(2, 2, symmetric=.true.)
cons = [trace(xs) == 1.0_dp, index(xs, 1, 2) == 0.2_dp]
prob = problem(maximize(von_neumann_entr(xs, [2, 2])), cons)
call run('vneq', prob, [xs], cons)
! quantum relative entropy and conditional entropy
y2 = ref_matrix('in_Y2', 2)
xs = variable(2, 2, symmetric=.true.)
cons = [trace(xs) == 1.0_dp, index(xs, 1, 2) == 0.1_dp]
prob = problem(minimize(quantum_rel_entr(xs, constant(y2))), cons)
call run('qre', prob, [xs], cons, tol=etol)
rho = variable(4, 4, symmetric=.true.)
cons = [trace(rho) == 1.0_dp, index(rho, 1, 4) == 0.2_dp, index(rho, 2, 3) == 0.1_dp, psd(rho)]
prob = problem(maximize(quantum_cond_entr(rho, [2, 2], 0, [2, 2])), cons)
call run('qce', prob, [rho], cons, tol=etol)
end subroutine test_quantum_problems

!> parametrized problems (DPP): canonicalized once, re-solved with new parameter values;
!> the solutions equal those of the same problems with constants
subroutine test_dpp_atoms()
type(expr) :: x, p, pa
type(constraint), allocatable :: cons(:)
type(problem) :: prob, prob2
real(kind=dp) :: q2(4), a0(3, 3), a1(3, 3), v1, v2
integer :: nc
! kl_div with a parameter second argument
x = variable(4)
p = parameter(4, nonneg=.true.)
cons = [sum(x) == 1.0_dp, matmul(reshape([1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp], [1, 4]), x) &
   == 2.2_dp]
prob = problem(minimize(sum(kl_div(x, p))), cons)
call check_true('dpp kl_div is_dpp', prob%is_dpp())
call p%set_value(ref('kl_in_q'))
call prob%solve()
call check('dpp kl value', [prob%value], atol=stol, rtol=stol, expected=ref('kl_value'))
nc = num_canonicalizations()
q2 = [0.4_dp, 0.3_dp, 0.2_dp, 0.1_dp]
call p%set_value(q2)
call prob%solve()
call check_true('dpp kl cached', num_canonicalizations() == nc)
v1 = prob%value
x = variable(4)
cons = [sum(x) == 1.0_dp, matmul(reshape([1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp], [1, 4]), x) &
   == 2.2_dp]
prob2 = problem(minimize(sum(kl_div(x, q2))), cons)
call prob2%solve()
call check('dpp kl new value', [v1], atol=stol, rtol=stol, expected=[prob2%value])
! lambda_max of a parameter-affine matrix (not known to be symmetric: symmetry constraint)
a0 = ref_matrix('eig_in_A0', 3)
a1 = ref_matrix('eig_in_A1', 3)
x = variable(1)
pa = parameter(3, 3)
call pa%set_value(a0)
prob = problem(minimize(lambda_max(pa + x*a1)), [x >= -1.0_dp, x <= 1.0_dp])
call check_true('dpp lambda_max is_dpp', prob%is_dpp())
call prob%solve()
v1 = prob%value
call pa%set_value(a0 + 0.5_dp*eye(3))
call prob%solve()
v2 = prob%value
x = variable(1)
prob2 = problem(minimize(lambda_max(a0 + x*a1)), [x >= -1.0_dp, x <= 1.0_dp])
call prob2%solve()
call check('dpp lambda_max values', [v1, v2], atol=stol, rtol=stol, &
   expected=[prob2%value, prob2%value + 0.5_dp])
end subroutine test_dpp_atoms

end program test_atoms_exp_psd
