!> Tests of disciplined geometric programming against cvxpy 1.9.4 (tools/ref_dgp_dqcp.py):
!> log-log curvature classifications, is_dgp of problems (with and without DPP), and the
!> solutions of geometric programs solved with problem%solve(gp=.true.): box volume
!> maximization, the DGP tutorial problem, a vector posynomial design, Perron-Frobenius
!> eigenvalue matrix completion, one_minus_pos and diff_pos, eye_minus_inv, gmatmul and
!> cumprod, variable bounds, a parametrized problem re-solved without re-canonicalization,
!> infeasible problems and errors.
program test_dgp
use cvxfort
use cvf_canon, only: num_canonicalizations
use cvf_kinds, only: pos_inf
use cvf_test_utils, only: load_reference, ref, check, check_true, finish_tests
implicit none
real(kind=dp), parameter :: vtol = 1.0e-6_dp, xtol = 1.0e-4_dp

call load_reference('test/reference_dgp_dqcp.txt')
call test_classify()
call test_box()
call test_tutorial()
call test_posynomial()
call test_pf()
call test_one_minus_pos()
call test_eye_minus_inv()
call test_gmatmul()
call test_bounds()
call test_param()
call test_infeasible()
call test_errors()
call finish_tests('test_dgp')

contains

real(kind=dp) function b2r(l)
logical, intent(in) :: l
b2r = merge(1.0_dp, 0.0_dp, l)
end function b2r

integer function curv_code(s)
character(len=*), intent(in) :: s
select case (s)
case ('LOG-LOG CONSTANT')
   curv_code = 0
case ('LOG-LOG AFFINE')
   curv_code = 1
case ('LOG-LOG CONVEX')
   curv_code = 2
case ('LOG-LOG CONCAVE')
   curv_code = 3
case default
   curv_code = 4
end select
end function curv_code

subroutine test_classify()
type(expr) :: x, y, z, v, xm, e(40), p
type(problem) :: probs(6)
real(kind=dp) :: a(2, 3), g(2, 3), pm(3, 3), cv(40), dg(40), pdgp(6), pdpp(6)
integer :: i
x = variable(pos=.true.)
y = variable(pos=.true.)
z = variable(pos=.true.)
v = variable(3, pos=.true.)
xm = variable(2, 2, pos=.true.)
a = reshape([1.0_dp, 0.3_dp, 2.0_dp, 1.0_dp, 0.5_dp, 2.0_dp], [2, 3])
g = reshape([1.0_dp, 0.5_dp, -0.5_dp, 0.0_dp, 2.0_dp, -1.0_dp], [2, 3])
pm = reshape([2.0_dp, 0.5_dp, 1.0_dp, 0.5_dp, 1.0_dp, 0.3_dp, 1.0_dp, 0.3_dp, 3.0_dp], [3, 3])
e(1) = x
e(2) = constant(2.0_dp)
e(3) = x*y
e(4) = x + y
e(5) = 3.0_dp*power(x, 0.5_dp)*power(y, -1.5_dp)
e(6) = x/y
e(7) = maximum(x, y)
e(8) = minimum(x, y)
e(9) = exp(x)
e(10) = log(x)
e(11) = one_minus_pos(x)
e(12) = x - y
e(13) = prod(v)
e(14) = sum(v)
e(15) = a .mm. v
e(16) = geo_mean(v)
e(17) = pf_eigenvalue(xm)
e(18) = eye_minus_inv(xm)
e(19) = gmatmul(g, v)
e(20) = cumprod(v)
e(21) = trace(xm)
e(22) = pnorm(v, 2.0_dp)
e(23) = norm1(v)
e(24) = norm_inf(v)
e(25) = inv_pos(x + y)
e(26) = sqrt(x + y)
e(27) = x*y + one_minus_pos(z)
e(28) = -x
e(29) = constant(-2.0_dp)
e(30) = quad_over_lin(v, x)
e(31) = diff_pos(x, y)
e(32) = max(v)
e(33) = quad_form(v, pm)
e(34) = xexp(x)
e(35) = prod(xm, dim=1)
e(36) = sum(xm, dim=2)
e(37) = x*minimum(y, z)
e(38) = maximum(x*y, z)/x
e(39) = one_minus_pos(x*y)*z
e(40) = power(one_minus_pos(x), -2.0_dp)
do i = 1, 40
   cv(i) = curv_code(log_log_curvature(e(i)))
   dg(i) = b2r(is_dgp(e(i)))
end do
call check('dgp_curv', cv, atol=0.0_dp, rtol=0.0_dp)
call check('dgp_isdgp', dg, atol=0.0_dp, rtol=0.0_dp)
call check_true('log-log affine x*y', is_log_log_affine(e(3)))
call check_true('log-log constant 2', is_log_log_constant(e(2)))
call check_true('posynomial convex, not concave', is_log_log_convex(e(4)) .and. &
   .not. is_log_log_concave(e(4)))
p = parameter(pos=.true.)
call p%set_value(2.0_dp)
probs(1) = problem(minimize(x + y), [x*y >= 1.0_dp])
probs(2) = problem(maximize(x*y), [x + y <= 1.0_dp])
probs(3) = problem(minimize(x*y), [x + y <= 1.0_dp])
probs(4) = problem(minimize(x - y))
probs(5) = problem(minimize(x + y), [x + y == 1.0_dp])
probs(6) = problem(minimize(p*x + y), [x*y >= p])
do i = 1, 6
   pdgp(i) = b2r(probs(i)%is_dgp())
   pdpp(i) = b2r(probs(i)%is_dgp(dpp=.true.))
end do
call check('dgp_prob_isdgp', pdgp, atol=0.0_dp, rtol=0.0_dp)
call check('dgp_prob_isdpp', pdpp, atol=0.0_dp, rtol=0.0_dp)
call check_true('is_dpp(context=dgp)', probs(6)%is_dpp(context='dgp'))
end subroutine test_classify

subroutine test_box()
type(expr) :: h, w, d
type(problem) :: prob
h = variable(pos=.true.)
w = variable(pos=.true.)
d = variable(pos=.true.)
prob = problem(maximize(h*w*d), [100.0_dp >= 2.0_dp*(h*w + h*d), 10.0_dp >= w*d, &
   0.5_dp <= h/w, h/w <= 2.0_dp, 0.5_dp <= d/w, d/w <= 2.0_dp])
call check_true('box is_dgp, not is_dcp', prob%is_dgp() .and. .not. prob%is_dcp())
call prob%solve(gp=.true.)
call check_true('box status', prob%status == 'optimal')
call check('box_value', [prob%value], atol=vtol, rtol=vtol)
call check('box_x', [h%value_scalar(), w%value_scalar(), d%value_scalar()], atol=xtol, &
   rtol=xtol)
end subroutine test_box

subroutine test_tutorial()
type(expr) :: x, y, z
type(problem) :: prob
real(kind=dp) :: duals(4)
integer :: i
x = variable(pos=.true.)
y = variable(pos=.true.)
z = variable(pos=.true.)
prob = problem(maximize(x*y*z), [4.0_dp*x*y*z + 2.0_dp*x*z <= 10.0_dp, x <= 2.0_dp*y, &
   y <= 2.0_dp*x, z >= 1.0_dp])
call prob%solve(gp=.true.)
call check('tut_value', [prob%value], atol=vtol, rtol=vtol)
call check('tut_x', [x%value_scalar(), y%value_scalar(), z%value_scalar()], atol=xtol, &
   rtol=xtol)
do i = 1, 4
   duals(i) = prob%constraints(i)%dual_scalar()
end do
call check('tut_duals', duals, atol=1.0e-5_dp, rtol=1.0e-4_dp)
end subroutine test_tutorial

subroutine test_posynomial()
type(expr) :: v
type(problem) :: prob
real(kind=dp) :: a(2, 3)
v = variable(3, pos=.true.)
a = reshape([1.0_dp, 0.3_dp, 2.0_dp, 1.0_dp, 0.5_dp, 2.0_dp], [2, 3])
prob = problem(minimize(sum(inv_pos(v)) + max(v)), [(a .mm. v) <= [4.0_dp, 5.0_dp], &
   1.0_dp <= prod(v), geo_mean(v) <= 1.5_dp])
call prob%solve(gp=.true.)
call check('posy_value', [prob%value], atol=vtol, rtol=vtol)
call check('posy_x', v%value_vec(), atol=xtol, rtol=xtol)
end subroutine test_posynomial

subroutine test_pf()
type(expr) :: x
type(problem) :: prob
real(kind=dp), allocatable :: xv(:, :)
x = variable(3, 3, pos=.true.)
prob = problem(minimize(pf_eigenvalue(x)), [index(x, 1, 1) == 1.0_dp, &
   index(x, 1, 3) == 1.9_dp, index(x, 2, 2) == 0.8_dp, index(x, 3, 1) == 3.2_dp, &
   index(x, 3, 2) == 5.9_dp, &
   index(x, 1, 2)*index(x, 2, 1)*index(x, 2, 3)*index(x, 3, 3) == 1.0_dp])
call prob%solve(gp=.true.)
call check('pf_value', [prob%value], atol=vtol, rtol=vtol)
xv = x%value()
call check('pf_x', reshape(transpose(xv), [9]), atol=xtol, rtol=xtol)
end subroutine test_pf

subroutine test_one_minus_pos()
type(expr) :: x, y
type(problem) :: prob
x = variable(pos=.true.)
y = variable(pos=.true.)
prob = problem(maximize(x*y), [y <= one_minus_pos(x)])
call prob%solve(gp=.true.)
call check('omp_value', [prob%value], atol=vtol, rtol=vtol)
call check('omp_x', [x%value_scalar(), y%value_scalar()], atol=1.0e-3_dp, rtol=1.0e-3_dp)
prob = problem(maximize(x*y*y), [x <= diff_pos(constant(3.0_dp), y)])
call prob%solve(gp=.true.)
call check('dpos_value', [prob%value], atol=vtol, rtol=vtol)
call check('dpos_x', [x%value_scalar(), y%value_scalar()], atol=1.0e-3_dp, rtol=1.0e-3_dp)
end subroutine test_one_minus_pos

subroutine test_eye_minus_inv()
type(expr) :: x
type(problem) :: prob
real(kind=dp), allocatable :: xv(:, :), r(:)
x = variable(2, 2, pos=.true.)
prob = problem(minimize(trace(eye_minus_inv(x))), [geo_mean(diag(x)) == 0.1_dp, &
   geo_mean(hstack([index(x, 1, 2), index(x, 2, 1)])) == 0.1_dp])
call prob%solve(gp=.true.)
call check('emi_value', [prob%value], atol=vtol, rtol=vtol)
xv = x%value()
! the off-diagonal entries are not unique (only their product is): check the diagonal
r = ref('emi_x')
call check('emi_x diagonal', [xv(1, 1), xv(2, 2)], atol=xtol, rtol=xtol, &
   expected=[r(1), r(4)])
call check('emi_x product', [xv(1, 2)*xv(2, 1)], atol=1.0e-7_dp, rtol=xtol, &
   expected=[r(2)*r(3)])
end subroutine test_eye_minus_inv

subroutine test_gmatmul()
type(expr) :: v
type(problem) :: prob
real(kind=dp) :: g(2, 3)
v = variable(3, pos=.true.)
g = reshape([1.0_dp, 0.5_dp, -0.5_dp, 0.0_dp, 2.0_dp, -1.0_dp], [2, 3])
prob = problem(minimize(sum(gmatmul(g, v)) + sum(inv_pos(v))), &
   [cumprod(v) <= [2.0_dp, 3.0_dp, 4.0_dp], v >= 0.5_dp])
call prob%solve(gp=.true.)
call check('gm_value', [prob%value], atol=vtol, rtol=vtol)
call check('gm_x', v%value_vec(), atol=xtol, rtol=xtol)
end subroutine test_gmatmul

subroutine test_bounds()
type(expr) :: x
type(problem) :: prob
x = variable(pos=.true., lb=[2.0_dp], ub=[5.0_dp])
prob = problem(minimize(x + inv_pos(x)))
call prob%solve(gp=.true.)
call check('bnd_value', [prob%value], atol=vtol, rtol=vtol)
call check('bnd_x', [x%value_scalar()], atol=xtol, rtol=xtol)
end subroutine test_bounds

subroutine test_param()
type(expr) :: a, x, y
type(problem) :: prob
real(kind=dp) :: avals(4), got(12)
integer :: i, n0
avals = [1.0_dp, 2.0_dp, 4.0_dp, 0.5_dp]
a = parameter(pos=.true.)
x = variable(pos=.true.)
y = variable(pos=.true.)
prob = problem(minimize(a*x + y), [x*y >= a, x <= 3.0_dp])
call check_true('param problem is DGP-DPP', prob%is_dgp(dpp=.true.))
n0 = num_canonicalizations()
do i = 1, 4
   call a%set_value(avals(i))
   call prob%solve(gp=.true.)
   got(3*i - 2:3*i) = [prob%value, x%value_scalar(), y%value_scalar()]
end do
call check_true('param: canonicalized once', num_canonicalizations() - n0 == 1)
call check('par_values', got, atol=xtol, rtol=xtol)
end subroutine test_param

subroutine test_infeasible()
type(expr) :: x
type(problem) :: prob
x = variable(pos=.true.)
prob = problem(minimize(x), [x >= 2.0_dp, x <= 1.0_dp])
call prob%solve(gp=.true.)
call check_true('infeasible gp: status', prob%status == 'infeasible')
call check_true('infeasible gp: value inf', prob%value == pos_inf())
call check_true('infeasible gp: no value', x%value_scalar() /= x%value_scalar())
prob = problem(maximize(x), [x >= 2.0_dp, x <= 1.0_dp])
call prob%solve(gp=.true.)
call check_true('infeasible gp maximize: value 0 (cvxpy exp(-inf))', prob%value == 0.0_dp)
end subroutine test_infeasible

subroutine test_errors()
type(expr) :: x, y, z
type(problem) :: prob
integer :: st
character(len=:), allocatable :: msg
x = variable(pos=.true.)
y = variable(pos=.true.)
z = variable()
prob = problem(minimize(x - y))
call prob%solve(gp=.true., stat=st, errmsg=msg)
call check_true('not DGP: error', st /= 0 .and. index(msg, 'DGP') > 0)
prob = problem(minimize(z), [z >= 1.0_dp])
call prob%solve(gp=.true., stat=st, errmsg=msg)
call check_true('DCP but not DGP: error', st /= 0 .and. index(msg, 'DCP') > 0)
call prob%solve(gp=.true., qcp=.true., stat=st, errmsg=msg)
call check_true('gp and qcp: error', st /= 0)
end subroutine test_errors

end program test_dgp
