!> Tests of parameters and DPP against cvxpy 1.9.4 (tools/ref_dpp_mip.py): is_dpp / is_dcp
!> classifications, re-solve sequences of DPP problems (Lasso path, portfolio gamma path,
!> parametrized constraint matrix) without re-canonicalization, get_problem_data after
!> parameter changes, a non-DPP problem (re-canonicalized at each solve) and the errors.
program test_dpp
use, intrinsic :: iso_fortran_env, only: int64
use cvf_kinds, only: dp
use cvf_sparse, only: csc_to_dense
use cvf_expression
use cvf_atoms_affine
use cvf_constraint
use cvf_atoms_quad
use cvf_problem
use cvf_canon, only: num_canonicalizations
use cvf_test_utils, only: load_reference, ref, ref_matrix, check, check_true, finish_tests
implicit none
real(kind=dp), parameter :: dtol = 1.0e-10_dp, stol = 2.0e-6_dp

call load_reference('test/reference_dpp_mip.txt')
call test_classify()
call test_lasso()
call test_portfolio()
call test_param_matrix()
call test_non_dpp()
call test_param_subtree()
call test_errors()
call finish_tests('test_dpp')

contains

!> compare get_problem_data with cvxpy's data <name>_*
subroutine cmp_data(name, prob)
character(len=*), intent(in) :: name
type(problem), intent(inout) :: prob
type(problem_data) :: data
real(kind=dp), allocatable :: dims(:), a(:, :), p(:, :)
integer :: n, m
call prob%get_problem_data(data)
dims = ref(name//'_dims')
n = nint(dims(1))
m = nint(dims(2))
call check_true(name//' dims', size(data%q) == n .and. size(data%b) == m)
if (size(data%q) /= n .or. size(data%b) /= m) then
   write (*, '(a,4i5)') '   got n, m / expected: ', size(data%q), size(data%b), n, m
   return
end if
a = csc_to_dense(data%a)
call check(name//' A', reshape(transpose(a), [m*n]), atol=dtol, rtol=dtol, &
   expected=ref(name//'_A'))
call check(name//' b', data%b, atol=dtol, rtol=dtol, expected=ref(name//'_b'))
call check(name//' q', data%q, atol=dtol, rtol=dtol, expected=ref(name//'_q'))
p = csc_to_dense(data%p)
call check(name//' P', reshape(transpose(p), [n*n]), atol=dtol, rtol=dtol, &
   expected=ref(name//'_P'))
call check(name//' offset', [data%offset], atol=dtol, rtol=dtol, &
   expected=ref(name//'_offset'))
end subroutine cmp_data

real(kind=dp) function b2r(l)
logical, intent(in) :: l
b2r = merge(1.0_dp, 0.0_dp, l)
end function b2r

subroutine test_classify()
type(expr) :: x, y, p, q, pn, pv, pm, e(15)
type(problem) :: probs(6)
real(kind=dp) :: dpp(15), dcp(15), pdpp(6), pdcp(6)
integer :: i
x = variable(3)
y = variable()
p = parameter()
q = parameter()
pn = parameter(nonneg=.true.)
pv = parameter(3)
pm = parameter(2, 3)
e(1) = p*x
e(2) = (p*p)*x
e(3) = p*q*x
e(4) = (p + q)*x
e(5) = transpose(pv) .mm. x
e(6) = multiply(pv, x) + pv
e(7) = pm .mm. x
e(8) = x/p
e(9) = sum_squares(p*x)
e(10) = pn*sum_squares(x)
e(11) = p*sum_squares(x)
e(12) = quad_over_lin(x, pn)
e(13) = sum_squares(x - pv)
e(14) = 2.0_dp*p*x
e(15) = transpose(p*constant([1.0_dp, 2.0_dp, 3.0_dp])) .mm. x
do i = 1, 15
   dpp(i) = b2r(e(i)%is_dpp())
   dcp(i) = b2r(e(i)%is_dcp())
end do
call check('classify expr is_dpp', dpp, expected=ref('cls_expr_dpp'))
call check('classify expr is_dcp', dcp, expected=ref('cls_expr_dcp'))
probs(1) = problem(minimize(sum_squares(x - pv) + pn*sum(x)), [x >= -1.0_dp])
probs(2) = problem(minimize(quad_over_lin(x, pn)), [sum(x) == 1.0_dp])
probs(3) = problem(minimize(sum(x)), [(pm .mm. x) <= [1.0_dp, 1.0_dp], x >= p])
probs(4) = problem(minimize(sum(x)), [(p*q)*x >= 1.0_dp])
probs(5) = problem(maximize((transpose(pv) .mm. x) - pn*sum_squares(x)), &
   [sum(x) == 1.0_dp, x >= 0.0_dp])
probs(6) = problem(minimize(y), [y >= p*p])
do i = 1, 6
   pdpp(i) = b2r(probs(i)%is_dpp())
   pdcp(i) = b2r(probs(i)%is_dcp())
end do
call check('classify problem is_dpp', pdpp, expected=ref('cls_prob_dpp'))
call check('classify problem is_dcp', pdcp, expected=ref('cls_prob_dcp'))
call check_true('is_dcp(dpp=.true.)', probs(1)%is_dcp(dpp=.true.) .and. &
   .not. probs(2)%is_dcp(dpp=.true.))
! the DPP scope is left after the checks: parameters are constants again
call check_true('scope restored', p%is_constant() .and. .not. dpp_scope_active())
end subroutine test_classify

!> the Lasso path: 50 values of lambda, one canonicalization
subroutine test_lasso()
real(kind=dp), allocatable :: a(:, :), b(:), lams(:), vals(:), xs(:, :)
type(expr) :: x, t, lam
type(problem) :: prob
integer :: k, n0, n1
integer(int64) :: c0, c1, c2, rate
real(kind=dp) :: v(50), err
a = ref_matrix('lasso_in_A', 8)
b = ref('lasso_in_b')
lams = ref('lasso_lams')
vals = ref('lasso_values')
xs = ref_matrix('lasso_x', 8)
lam = parameter(nonneg=.true.)
x = variable(8)
t = variable(8)
prob = problem(minimize(sum_squares((a .mm. x) - b) + lam*sum(t)), [x <= t, -t <= x])
n0 = num_canonicalizations()
err = 0.0_dp
call system_clock(c0, rate)
do k = 1, size(lams)
   call lam%set_value(lams(k))
   call prob%solve()
   v(k) = prob%value
   err = max(err, maxval(abs(x%value_vec() - xs(k, :))))
end do
call system_clock(c1)
n1 = num_canonicalizations()
call check('lasso path values', v, atol=stol, rtol=stol, expected=vals)
call check_true('lasso path solutions', err < 1.0e-5_dp)
call check_true('lasso path: one canonicalization for 50 solves', n1 - n0 == 1)
! the same path re-canonicalized at each solve (ignore_dpp)
do k = 1, size(lams)
   call lam%set_value(lams(k))
   call prob%solve(ignore_dpp=.true.)
   v(k) = prob%value
end do
call system_clock(c2)
call check('lasso path values (ignore_dpp)', v, atol=stol, rtol=stol, expected=vals)
call check_true('lasso ignore_dpp canonicalizes each time', &
   num_canonicalizations() - n1 == size(lams))
write (*, '(a,f8.4,a,f8.4,a)') '   lasso path, 50 solves: DPP ', real(c1 - c0, dp)/rate, &
   ' s, re-canonicalizing ', real(c2 - c1, dp)/rate, ' s'
call lam%set_value(0.7_dp)
call cmp_data('lasso_data', prob)
end subroutine test_lasso

!> mean-variance portfolio: maximize mu'w - gamma w'Sigma w over 50 values of gamma
subroutine test_portfolio()
real(kind=dp), allocatable :: mu(:), sigma(:, :), gammas(:), ws(:, :), duals(:)
type(expr) :: w, gamma, mup
type(problem) :: prob
type(constraint), allocatable :: cons(:)
real(kind=dp) :: v(50), d(50), err
integer :: k, n0
mu = ref('port_in_mu')
sigma = ref_matrix('port_in_Sigma', 6)
gammas = ref('port_gammas')
ws = ref_matrix('port_w', 6)
duals = ref('port_dual')
gamma = parameter(nonneg=.true.)
mup = parameter(6)
w = variable(6)
cons = [sum(w) == 1.0_dp, w >= 0.0_dp]
prob = problem(maximize((transpose(mup) .mm. w) - gamma*quad_form(w, sigma)), cons)
call mup%set_value(mu)
n0 = num_canonicalizations()
err = 0.0_dp
do k = 1, size(gammas)
   call gamma%set_value(gammas(k))
   call prob%solve()
   v(k) = prob%value
   d(k) = cons(1)%dual_scalar()
   err = max(err, maxval(abs(w%value_vec() - ws(k, :))))
end do
call check('portfolio values', v, atol=stol, rtol=stol, expected=ref('port_values'))
call check('portfolio duals', d, atol=1.0e-5_dp, rtol=1.0e-5_dp, expected=duals)
call check_true('portfolio weights', err < 1.0e-5_dp)
call check_true('portfolio: one canonicalization', num_canonicalizations() - n0 == 1)
call gamma%set_value(3.0_dp)
call mup%set_value(mu(size(mu):1:-1))
call cmp_data('port_data', prob)
call prob%solve()
call check('portfolio new mu value', [prob%value], atol=stol, rtol=stol, &
   expected=ref('port_mu2_value'))
call check('portfolio new mu w', w%value_vec(), atol=1.0e-5_dp, rtol=1.0e-5_dp, &
   expected=ref('port_mu2_w'))
call check_true('portfolio: still one canonicalization', num_canonicalizations() - n0 == 1)
end subroutine test_portfolio

!> a parametrized constraint matrix A and right-hand side b
subroutine test_param_matrix()
type(expr) :: ap, bp, x
type(problem) :: prob
type(constraint), allocatable :: cons(:)
character(len=1) :: k1
integer :: k, n0
real(kind=dp), parameter :: c(1, 4) = reshape([-1.0_dp, -2.0_dp, 0.5_dp, -1.5_dp], [1, 4])
ap = parameter(3, 4)
bp = parameter(3)
x = variable(4)
cons = [(ap .mm. x) <= bp, x >= 0.0_dp, x <= 2.0_dp]
prob = problem(minimize(c .mm. x), cons)
n0 = num_canonicalizations()
do k = 1, 2
   write (k1, '(i1)') k
   call ap%set_value(ref_matrix('pa_in_A'//k1, 4))
   call bp%set_value(ref('pa_in_b'//k1))
   call cmp_data('pa_data'//k1, prob)
   call prob%solve()
   call check('param matrix value '//k1, [prob%value], atol=stol, rtol=stol, &
      expected=ref('pa_value'//k1))
   call check('param matrix x '//k1, x%value_vec(), atol=1.0e-5_dp, rtol=1.0e-5_dp, &
      expected=ref('pa_x'//k1))
   call check('param matrix dual '//k1, cons(1)%dual_vec(), atol=1.0e-5_dp, &
      rtol=1.0e-5_dp, expected=ref('pa_dual'//k1))
end do
call check_true('param matrix: one canonicalization', num_canonicalizations() - n0 == 1)
end subroutine test_param_matrix

!> a parametrized problem that is not DPP: warning, canonicalized at each solve
subroutine test_non_dpp()
type(expr) :: p, x
type(problem) :: prob
integer :: n0, st
character(len=:), allocatable :: msg
p = parameter(nonneg=.true.)
x = variable(3)
prob = problem(minimize(quad_over_lin(x, p) + sum(x)), [x >= -3.0_dp])
call check_true('non-DPP: is_dcp and not is_dpp', prob%is_dcp() .and. .not. prob%is_dpp())
n0 = num_canonicalizations()
call p%set_value(0.5_dp)
call prob%solve()
call check('non-DPP value 1', [prob%value], atol=stol, rtol=stol, expected=ref('nd_value1'))
call check('non-DPP x 1', x%value_vec(), atol=stol, rtol=stol, expected=ref('nd_x1'))
call cmp_data('nd_data1', prob)
call p%set_value(2.0_dp)
call prob%solve()
call check('non-DPP value 2', [prob%value], atol=stol, rtol=stol, expected=ref('nd_value2'))
call check('non-DPP x 2', x%value_vec(), atol=stol, rtol=stol, expected=ref('nd_x2'))
call cmp_data('nd_data2', prob)
call check_true('non-DPP: canonicalized at each call', num_canonicalizations() - n0 == 4)
call check_true('non-DPP: warned once', prob%dpp_warned)
call prob%solve(stat=st, errmsg=msg, enforce_dpp=.true.)
call check_true('non-DPP: enforce_dpp raises', st /= 0)
end subroutine test_non_dpp

!> a constant subtree with parameters (sum_squares(p)) is canonicalized as in cvxpy
subroutine test_param_subtree()
type(expr) :: pv, x
type(problem) :: prob
pv = parameter(3)
x = variable(3)
prob = problem(minimize(sum(x)), [x >= -1.0_dp, sum_squares(pv) <= sum(x) + 5.0_dp])
call pv%set_value([1.0_dp, -2.0_dp, 0.5_dp])
call check_true('parameter subtree problem is DPP', prob%is_dpp())
call cmp_data('ps_data', prob)
call prob%solve()
call check('parameter subtree value', [prob%value], atol=stol, rtol=stol, &
   expected=ref('ps_value'))
call check('parameter subtree x', x%value_vec(), atol=stol, rtol=stol, expected=ref('ps_x'))
end subroutine test_param_subtree

subroutine test_errors()
type(expr) :: p, x
type(problem) :: prob
integer :: st
character(len=:), allocatable :: msg
p = parameter()
x = variable()
prob = problem(minimize(x), [x >= p])
call prob%solve(stat=st, errmsg=msg)
call check_true('parameter without value: error', st /= 0)
if (st /= 0) call check_true('parameter without value: message', index(msg, 'Parameter') > 0)
call p%set_value(2.5_dp)
call prob%solve(stat=st)
call check_true('after set_value', st == 0 .and. abs(prob%value - 2.5_dp) < 1.0e-7_dp)
call p%set_value(-1.0_dp)
call prob%solve(stat=st)
call check_true('re-solve after set_value', st == 0 .and. abs(prob%value + 1.0_dp) < 1.0e-7_dp)
call prob%solve(stat=st, enforce_dpp=.true., ignore_dpp=.true.)
call check_true('enforce_dpp and ignore_dpp: error', st /= 0)
end subroutine test_errors

end program test_dpp
