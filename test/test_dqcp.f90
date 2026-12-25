!> Tests of disciplined quasiconvex programming against cvxpy 1.9.4 (tools/ref_dgp_dqcp.py):
!> quasiconvexity classifications, and the solutions of quasiconvex programs solved by
!> bisection with problem%solve(qcp=.true.): the DQCP tutorial ratio problem, length
!> minimization, dist_ratio, ceil, condition number minimization, gen_lambda_max, products
!> and ratios (minimized and maximized), sign, explicit bisection bounds, infeasible problems
!> and errors.  Values are compared within the bisection tolerance.
program test_dqcp
use cvxfort
use cvf_kinds, only: pos_inf, neg_inf
use cvf_test_utils, only: load_reference, ref, ref_matrix, check, check_true, finish_tests
implicit none
real(kind=dp), parameter :: vtol = 1.0e-5_dp, xtol = 2.0e-3_dp

call load_reference('test/reference_dgp_dqcp.txt')
call test_classify()
call test_tutorial()
call test_length()
call test_dist_ratio()
call test_ceil()
call test_condition_number()
call test_gen_lambda_max()
call test_products()
call test_ratio()
call test_sign()
call test_infeasible()
call test_errors()
call finish_tests('test_dqcp')

contains

real(kind=dp) function b2r(l)
logical, intent(in) :: l
b2r = merge(1.0_dp, 0.0_dp, l)
end function b2r

subroutine test_classify()
type(expr) :: x, u, u2, wn, v, m, b, e(25)
real(kind=dp) :: qcvx(25), qccv(25), dq(25)
real(kind=dp) :: a3(3), b3(3)
integer :: i
x = variable()
u = variable(nonneg=.true.)
u2 = variable(nonneg=.true.)
wn = variable(nonpos=.true.)
v = variable(3)
m = variable(2, 2)
b = variable(2, 2)
a3 = [1.0_dp, 0.0_dp, 0.0_dp]
b3 = [0.0_dp, 1.0_dp, 0.0_dp]
e(1) = ceil(x)
e(2) = floor(x)
e(3) = sign(x)
e(4) = length(v)
e(5) = x/u
e(6) = multiply(u, wn)
e(7) = multiply(u, u2)
e(8) = dist_ratio(v, a3, b3)
e(9) = condition_number(m)
e(10) = gen_lambda_max(m, b)
e(11) = -ceil(x)
e(12) = maximum(ceil(x), length(v))
e(13) = minimum(multiply(u, u2), sqrt(u))
e(14) = exp(length(v))
e(15) = ceil(x) + floor(x)
e(16) = sqrt(u)/u2
e(17) = abs(x)/u
e(18) = multiply(x, u)
e(19) = 2.0_dp*ceil(x) + 1.0_dp
e(20) = sign(v)
e(21) = square(x)
e(22) = ceil(abs(x))
e(23) = max(hstack([ceil(x), length(v)]))
e(24) = length(v)*2.0_dp
e(25) = -sqrt(x)/u
do i = 1, 25
   qcvx(i) = b2r(is_quasiconvex(e(i)))
   qccv(i) = b2r(is_quasiconcave(e(i)))
   dq(i) = b2r(is_dqcp(e(i)))
end do
call check('dqcp_qcvx', qcvx, atol=0.0_dp, rtol=0.0_dp)
call check('dqcp_qccv', qccv, atol=0.0_dp, rtol=0.0_dp)
call check('dqcp_isdqcp', dq, atol=0.0_dp, rtol=0.0_dp)
call check_true('quasilinear ceil', is_quasilinear(e(1)))
! intrinsic floor and sign remain available for reals
call check_true('intrinsic floor/sign', floor(2.5_dp) == 2 .and. sign(1.0_dp, -2.0_dp) < 0)
end subroutine test_classify

subroutine test_tutorial()
type(expr) :: x, y
type(problem) :: prob
x = variable()
y = variable(pos=.true.)
prob = problem(minimize(-sqrt(x)/y), [exp(x) <= y])
call check('q_isdqcp', [b2r(prob%is_dqcp()), b2r(prob%is_dcp())], atol=0.0_dp, rtol=0.0_dp)
call prob%solve(qcp=.true.)
call check_true('tutorial status', prob%status == 'optimal')
call check('tutq_value', [prob%value], atol=vtol, rtol=vtol)
call check('tutq_x', [x%value_scalar(), y%value_scalar()], atol=5.0e-3_dp, rtol=5.0e-3_dp)
end subroutine test_tutorial

subroutine test_length()
type(expr) :: x
type(problem) :: prob
real(kind=dp), allocatable :: a(:, :), b(:), res(:), xv(:)
integer :: k
a = ref_matrix('len_A', 10)
b = ref('len_b')
res = ref('len_values')
x = variable(10)
do k = 1, 3
   prob = problem(minimize(length(x)), [norm2((a .mm. x) - b) <= res(2*k)])
   call prob%solve(qcp=.true.)
   call check('len_values '//achar(48 + k), [prob%value], atol=0.0_dp, rtol=0.0_dp, &
      expected=[res(2*k - 1)])
   xv = x%value_vec()
   call check_true('length: feasible', norm2(matmul(a, xv) - b) <= res(2*k) + 1.0e-6_dp)
   call check_true('length: tail zero', all(abs(xv(nint(res(2*k - 1)) + 1:)) <= 1.0e-6_dp))
end do
end subroutine test_length

subroutine test_dist_ratio()
type(expr) :: x
type(problem) :: prob
x = variable(2)
prob = problem(minimize(dist_ratio(x, [0.0_dp, 0.0_dp], [3.0_dp, 0.0_dp])), &
   [x >= 1.0_dp, index(x, 1) <= 1.4_dp])
call prob%solve(qcp=.true.)
call check('dr_value', [prob%value], atol=vtol, rtol=vtol)
call check('dr_x', x%value_vec(), atol=xtol, rtol=xtol)
end subroutine test_dist_ratio

subroutine test_ceil()
type(expr) :: x
type(problem) :: prob
x = variable(2)
prob = problem(minimize(ceil(norm2(x - [0.5_dp, 0.0_dp]))), [sum(x) == 5.0_dp])
call prob%solve(qcp=.true.)
call check('ceil_value', [prob%value], atol=0.0_dp, rtol=0.0_dp)
end subroutine test_ceil

subroutine test_condition_number()
type(expr) :: a
type(problem) :: prob
real(kind=dp), allocatable :: av(:, :)
a = variable(2, 2, psd=.true.)
prob = problem(minimize(condition_number(a)), [index(a, 1, 1) == 2.0_dp, &
   index(a, 2, 2) == 3.0_dp, index(a, 1, 2) <= 2.0_dp, index(a, 1, 2) >= 1.0_dp, &
   index(a, 2, 1) <= 2.0_dp, index(a, 2, 1) >= 1.0_dp])
call prob%solve(qcp=.true.)
call check('cond_value', [prob%value], atol=vtol, rtol=vtol)
av = a%value()
call check('cond_x', reshape(transpose(av), [4]), atol=xtol, rtol=xtol)
end subroutine test_condition_number

subroutine test_gen_lambda_max()
type(expr) :: x
type(problem) :: prob
real(kind=dp) :: a0(2, 2), a1(2, 2), b0(2, 2)
a0 = reshape([2.0_dp, 1.0_dp, 1.0_dp, 3.0_dp], [2, 2])
a1 = reshape([1.0_dp, 0.0_dp, 0.0_dp, -1.0_dp], [2, 2])
b0 = reshape([2.0_dp, 0.5_dp, 0.5_dp, 1.0_dp], [2, 2])
x = variable()
prob = problem(minimize(gen_lambda_max(a0 + x*constant(a1), constant(b0))), &
   [x >= -1.0_dp, x <= 1.0_dp])
call prob%solve(qcp=.true.)
! as cvxpy, a bisection step stopped by Clarabel's iteration limit (user_limit) counts as
! feasible, and the bisection stops at cvxpy's interval instead of the exact minimum 2 at
! x = 1 (glm_value, glm_x); the point of that step comes from diverging iterates and agrees
! with cvxpy's only roughly
call check('glm_cvxpy_value', [prob%value], atol=1.0e-3_dp, rtol=1.0e-3_dp)
call check('glm_cvxpy_x', [x%value_scalar()], atol=xtol, rtol=xtol)
call check_true('glm above the exact minimum', all(prob%value > ref('glm_value') + 0.2_dp))
end subroutine test_gen_lambda_max

subroutine test_products()
type(expr) :: u, u2, wn
type(problem) :: prob
u = variable(nonneg=.true.)
u2 = variable(nonneg=.true.)
prob = problem(maximize(multiply(u, u2)), [u + 2.0_dp*u2 <= 4.0_dp])
call prob%solve(qcp=.true.)
call check('prod_value', [prob%value], atol=vtol, rtol=vtol)
call check('prod_x', [u%value_scalar(), u2%value_scalar()], atol=xtol, rtol=xtol)
wn = variable(nonpos=.true.)
prob = problem(minimize(multiply(u, wn)), [u <= 2.0_dp, wn >= -3.0_dp])
call prob%solve(qcp=.true.)
call check('mul_value', [prob%value], atol=vtol, rtol=vtol)
call check('mul_x', [u%value_scalar(), wn%value_scalar()], atol=xtol, rtol=xtol)
end subroutine test_products

subroutine test_ratio()
type(expr) :: x
type(problem) :: prob
x = variable(nonneg=.true.)
prob = problem(minimize((square(x) + 1.0_dp)/(x + 1.0_dp)), [x <= 3.0_dp])
call prob%solve(qcp=.true.)
call check('ratio_value', [prob%value], atol=vtol, rtol=vtol)
call check('ratio_x', [x%value_scalar()], atol=xtol, rtol=xtol)
call prob%solve(qcp=.true., low=0.0_dp, high=2.0_dp, eps=1.0e-8_dp)
call check('ratio_lh_value', [prob%value], atol=1.0e-7_dp, rtol=1.0e-7_dp)
call check('ratio_lh_x', [x%value_scalar()], atol=2.0e-4_dp, rtol=2.0e-4_dp)
prob = problem(maximize(sqrt(x)/(x + 1.0_dp)), [x <= 4.0_dp])
call prob%solve(qcp=.true.)
call check('mratio_value', [prob%value], atol=vtol, rtol=vtol)
call check('mratio_x', [x%value_scalar()], atol=5.0e-3_dp, rtol=5.0e-3_dp)
end subroutine test_ratio

subroutine test_sign()
type(expr) :: x
type(problem) :: prob
x = variable()
prob = problem(minimize(sign(x)), [x >= -3.0_dp, x <= 2.0_dp])
call prob%solve(qcp=.true.)
call check('sign_value', [prob%value], atol=0.0_dp, rtol=0.0_dp)
end subroutine test_sign

subroutine test_infeasible()
type(expr) :: x
type(problem) :: prob
x = variable()
prob = problem(minimize(ceil(x)), [x >= 2.0_dp, x <= 1.0_dp])
call prob%solve(qcp=.true.)
call check_true('infeasible qcp: status', prob%status == 'infeasible')
call check_true('infeasible qcp: value inf', prob%value == pos_inf())
prob = problem(maximize(ceil(x)), [x >= 2.0_dp, x <= 1.0_dp])
call prob%solve(qcp=.true.)
call check_true('infeasible qcp maximize: value -inf', prob%value == neg_inf())
end subroutine test_infeasible

subroutine test_errors()
type(expr) :: x, y
type(problem) :: prob
integer :: st
character(len=:), allocatable :: msg
x = variable()
y = variable()
! x*y with unknown signs is not quasiconvex
prob = problem(minimize(multiply(x, y)))
call check_true('not DQCP', .not. prob%is_dqcp())
call prob%solve(qcp=.true., stat=st, errmsg=msg)
call check_true('not DQCP: error', st /= 0 .and. index(msg, 'DQCP') > 0)
! a DCP problem with qcp=.true. is solved directly
prob = problem(minimize(square(x - 1.0_dp)))
call prob%solve(qcp=.true.)
call check_true('DCP with qcp', prob%status == 'optimal' .and. abs(x%value_scalar() - 1.0_dp) &
   < 1.0e-6_dp)
end subroutine test_errors

end program test_dqcp
