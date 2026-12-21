!> Tests of the piecewise-linear, norm and power atoms (cvf_atoms_pwl, cvf_atoms_norm,
!> cvf_atoms_power) against cvxpy 1.9.4 with CLARABEL (tools/ref_atoms_soc.py): values and
!> DCP classification of expressions on fixed data, the stuffed problem data of
!> get_problem_data, and the solutions (values, variables, duals) of small problems.
program test_atoms_soc
use cvf_kinds, only: dp, pos_inf
use cvf_sparse, only: csc_to_dense
use cvf_expression
use cvf_atoms_affine
use cvf_constraint
use cvf_atoms_quad
use cvf_atoms_pwl
use cvf_atoms_norm
use cvf_atoms_power
use cvf_power_tools
use cvf_problem
use cvf_test_utils, only: load_reference, ref, ref_matrix, check, check_true, finish_tests
implicit none
real(kind=dp), parameter :: dtol = 1.0e-10_dp, stol = 2.0e-6_dp

call load_reference('test/reference_atoms_soc.txt')
call test_power_tools()
call test_expressions()
call test_lasso()
call test_huber()
call test_hubc()
call test_cheb()
call test_socax()
call test_maxmin()
call test_geo()
call test_tv()
call test_pnorm()
call test_pnorm_concave()
call test_power()
call test_square()
call test_invprod()
call test_pwl()
call test_pwlax()
call test_mnorm()
call finish_tests('test_atoms_soc')

contains

!> compare the problem data, solve, compare the solution
subroutine run(name, prob, vars, cons, sol_tol)
character(len=*), intent(in) :: name
type(problem), intent(inout) :: prob
type(expr), intent(in) :: vars(:)
type(constraint), intent(in) :: cons(:)
real(kind=dp), intent(in), optional :: sol_tol
real(kind=dp) :: dt
type(problem_data) :: data
real(kind=dp), allocatable :: dims(:), cf(:), a(:, :), p(:, :)
integer :: n, m, k
dt = stol
if (present(sol_tol)) dt = sol_tol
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
         cone_dim(data%cones(k)) == nint(cf(3*k - 1)))
      if (data%cones(k)%kind == 5) call check(name//' alpha', [data%cones(k)%alpha], &
         expected=[cf(3*k)])
   end do
end if
call prob%solve()
call check_true(name//' status '//prob%status, prob%status == 'optimal')
call check(name//' value', [prob%value], atol=stol, rtol=stol, expected=ref(name//'_value'))
do k = 1, size(vars)
   call check(name//' x'//itoa(k), vars(k)%value_vec(), atol=dt, rtol=dt, &
      expected=ref(name//'_x'//itoa(k)))
end do
do k = 1, size(cons)
   call check(name//' dual'//itoa(k), cons(k)%dual_vec(), atol=dt, rtol=dt, &
      expected=ref(name//'_d'//itoa(k)))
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

! ---------------------------------------------------------------------------------------

subroutine test_power_tools()
type(fraction) :: f, pu, w(2)
type(fraction), allocatable :: ws(:), wd(:)
! Fraction(0.3).limit_denominator(1024) = 3/10; exact 0.1 has denominator 2^55
f = frac_limit_real(0.3_dp, 1024)
call check_true('limit_denominator 0.3', f%num == 3 .and. f%den == 10)
f = frac_limit_real(3.14159265358979_dp, 1000)
call check_true('limit_denominator pi', f%num == 355 .and. f%den == 113)
f = frac_of_real(0.1_dp)
call check_true('exact 0.1', f%num == 3602879701896397_i8 .and. f%den == 36028797018963968_i8)
! pow_high(3) = 3, (1/3, 2/3); pow_high(2.5) = 5/2, (2/5, 3/5)
call pow_high(3.0_dp, 1024, .true., pu, w)
call check_true('pow_high 3', pu%num == 3 .and. pu%den == 1 .and. w(1)%num == 1 .and. &
   w(1)%den == 3 .and. w(2)%num == 2 .and. w(2)%den == 3)
call pow_high(2.5_dp, 1024, .true., pu, w)
call check_true('pow_high 2.5', pu%num == 5 .and. pu%den == 2 .and. w(1)%num == 2 .and. &
   w(1)%den == 5)
! pow_neg(-1.5) = -3/2, (3/5, 2/5); pow_mid(0.7) = 7/10
call pow_neg(-1.5_dp, 1024, .true., pu, w)
call check_true('pow_neg -1.5', pu%num == -3 .and. pu%den == 2 .and. w(1)%num == 3 .and. &
   w(1)%den == 5 .and. w(2)%num == 2 .and. w(2)%den == 5)
call pow_mid(0.7_dp, 1024, .true., pu, w)
call check_true('pow_mid 0.7', pu%num == 7 .and. pu%den == 10)
! fracify([1, 2, 3]) = (1/6, 1/3, 1/2), dyadic completion (1/8, 1/4, 3/8, 1/4)
ws = fracify([1.0_dp, 2.0_dp, 3.0_dp], 1024, .true.)
call check_true('fracify ints', all(ws%num == [1, 1, 1]) .and. all(ws%den == [6, 3, 2]))
wd = dyad_completion(ws)
call check_true('dyad_completion', size(wd) == 4 .and. all(wd%num == [1, 1, 3, 1]) .and. &
   all(wd%den == [8, 4, 8, 4]))
! fracify([.23, .56, .87]) = (23/166, 28/83, 87/166)
ws = fracify([0.23_dp, 0.56_dp, 0.87_dp], 1024, .false.)
call check_true('fracify floats', all(ws%num == [23, 28, 87]) .and. &
   all(ws%den == [166, 83, 166]))
! fracify([3.4, 8, 1.5]) = (34/129, 80/129, 5/43)
ws = fracify([3.4_dp, 8.0_dp, 1.5_dp], 1024, .false.)
call check_true('fracify mixed', all(ws%num == [34, 80, 5]) .and. &
   all(ws%den == [129, 129, 43]))
end subroutine test_power_tools

!> value and DCP codes of an expression against cvxpy
subroutine ex(name, e)
character(len=*), intent(in) :: name
type(expr), intent(in) :: e
real(kind=dp), allocatable :: d(:)
integer :: c, s
call check('value '//name, e%value_vec(), atol=1.0e-10_dp, rtol=1.0e-10_dp, &
   expected=ref('e_'//name//'_val'))
d = ref('e_'//name//'_dcp')
select case (e%curvature())
case ('CONSTANT')
   c = 1
case ('AFFINE')
   c = 2
case ('CONVEX')
   c = 3
case ('CONCAVE')
   c = 4
case default
   c = 5
end select
select case (e%sign())
case ('NONNEGATIVE')
   s = 1
case ('NONPOSITIVE')
   s = 2
case ('ZERO')
   s = 3
case default
   s = 4
end select
call check_true('dcp '//name//' '//e%curvature()//' '//e%sign(), &
   c == nint(d(1)) .and. s == nint(d(2)))
end subroutine ex

subroutine test_expressions()
real(kind=dp), parameter :: xv(4) = [1.5_dp, -2.0_dp, 0.5_dp, 3.0_dp]
real(kind=dp), parameter :: pv(4) = [0.5_dp, 2.0_dp, 1.5_dp, 3.0_dp]
real(kind=dp) :: xm(3, 4), pm(3, 4)
type(expr) :: x, p, xx, pp
xm = transpose(reshape([1.0_dp, -2.0_dp, 0.5_dp, 4.0_dp, -1.5_dp, 3.0_dp, 2.0_dp, -0.5_dp, &
   2.5_dp, 0.0_dp, -3.0_dp, 1.0_dp], [4, 3]))
pm = transpose(reshape([1.0_dp, 2.0_dp, 0.5_dp, 4.0_dp, 1.5_dp, 3.0_dp, 2.0_dp, 0.5_dp, &
   2.5_dp, 1.0_dp, 3.0_dp, 1.0_dp], [4, 3]))
x = variable(4)
p = variable(4, nonneg=.true.)
xx = variable(3, 4)
pp = variable(3, 4, nonneg=.true.)
call x%set_value(xv)
call p%set_value(pv)
call xx%set_value(xm)
call pp%set_value(pm)
call ex('abs', abs(x))
call ex('pos', pos(x))
call ex('neg', neg_part(x))
call ex('maximum', maximum([x, -x, constant(0.5_dp)]))
call ex('minimum', minimum(x, 1.0_dp))
call ex('max', max(x))
call ex('min_ax0', min(xx, dim=1))
call ex('max_ax1', max(xx, dim=2))
call ex('sum_largest', sum_largest(x, 2.5_dp))
call ex('sum_smallest', sum_smallest(xx, 3.0_dp))
call ex('sum_largest_ax0', sum_largest(xx, 2.0_dp, dim=1))
call ex('cummax', cummax(x))
call ex('cummax_ax1', cummax(xx, dim=2))
call ex('dotsort', dotsort(x, [3.0_dp, 1.0_dp, -2.0_dp]))
call ex('ptp_ax0', ptp(xx, dim=1))
call ex('cvar', cvar(x, 0.5_dp))
call ex('scalene', scalene(x, 2.0_dp, 3.0_dp))
call ex('norm1', norm1(xx))
call ex('norm1_ax1', norm1(xx, dim=2))
call ex('norm_inf', norm_inf(x))
call ex('norm_inf_ax0', norm_inf(xx, dim=1))
call ex('pnorm3', pnorm(x, 3.0_dp))
call ex('pnorm15', pnorm(x, 1.5_dp))
call ex('pnorm05', pnorm(p, 0.5_dp))
call ex('pnormm2', pnorm(p, -2.0_dp))
call ex('norm2', norm2(x))
call ex('norm2_ax0', norm(xx, 2.0_dp, dim=1))
call ex('norm_fro', norm(xx, 'fro'))
call ex('norm_mat1', norm(xx, 1.0_dp))
call ex('norm_matinf', norm(xx, pos_inf()))
call ex('mixed_norm', mixed_norm(xx, 2.0_dp, 1.0_dp))
call ex('tv1', tv(x))
call ex('tv2', tv(xx))
call ex('power3', power(p, 3.0_dp))
call ex('power2', power(x, 2.0_dp))
call ex('power07', power(p, 0.7_dp))
call ex('powerm15', power(p, -1.5_dp))
call ex('sqrt', sqrt(p))
call ex('inv_pos', inv_pos(p))
call ex('square', square(x))
call ex('huber', huber(x, 1.0_dp))
call ex('huber2', huber(x, 2.0_dp))
call ex('geo_mean', geo_mean(p))
call ex('geo_mean_w', geo_mean(p, [1, 2, 3, 0]))
call ex('geo_mean_f', geo_mean(p, [0.3_dp, 0.2_dp, 0.4_dp, 0.1_dp]))
call ex('geo_mean_ax0', geo_mean(pp, dim=1))
call ex('geo_mean_ax1', geo_mean(pp, dim=2))
call ex('harmonic_mean', harmonic_mean(p))
call ex('inv_prod', inv_prod(p))
call ex('power3x', power(x, 3.0_dp))
call ex('sqrt_abs', sqrt(abs(x)))
call ex('square_abs', square(abs(x)))
call ex('abs_square', abs(square(x)))
call ex('square_negabs', square(-abs(x)))
call ex('geo_sqrt', geo_mean(sqrt(p)))
call ex('invpos_sqrt', inv_pos(sqrt(p)))
call ex('min_sqrt', minimum(x, sqrt(p)))
call ex('pnorm_abs', pnorm(abs(x), 3.0_dp))
call ex('dotsort_abs', dotsort(abs(x), [1.0_dp, 2.0_dp]))
call ex('dotsort_neg', dotsort(x, [-1.0_dp, -2.0_dp]))
call ex('max_neg', max(-p))
call ex('power4_abs', power(abs(x), 4.0_dp))
call ex('power3_abs', power(abs(x), 3.0_dp))
call ex('sum_largest_sqrt', sum_largest(sqrt(p), 2.0_dp))
call ex('huber_abs', huber(abs(x)))
call ex('norm1_neg', norm1(-p))
end subroutine test_expressions

! ---------------------------------------------------------------------------------------

subroutine test_lasso()
type(expr) :: x
type(constraint), allocatable :: cons(:)
type(problem) :: prob
x = variable(5)
cons = [sum(x) <= 2.0_dp]
prob = problem(minimize(sum_squares(matmul(ref_matrix('lasso_in_A', 5), x) - &
   ref('lasso_in_b')) + 0.5_dp*norm1(x)), cons)
call run('lasso', prob, [x], cons)
end subroutine test_lasso

subroutine test_huber()
type(expr) :: x
type(constraint), allocatable :: cons(:)
type(problem) :: prob
x = variable(3)
allocate (cons(0))
prob = problem(minimize(sum(huber(matmul(ref_matrix('huber_in_A', 3), x) - &
   ref('huber_in_b'), 1.0_dp))), cons)
call run('huber', prob, [x], cons)
end subroutine test_huber

subroutine test_hubc()
type(expr) :: x
type(constraint), allocatable :: cons(:)
type(problem) :: prob
x = variable(4)
cons = [sum(huber(x - ref('hubc_in_x0'), 0.5_dp)) <= 1.0_dp, x >= -3.0_dp]
prob = problem(minimize(matmul(ref('hubc_in_c'), x)), cons)
call run('hubc', prob, [x], cons)
end subroutine test_hubc

subroutine test_cheb()
type(expr) :: xc, r
type(constraint), allocatable :: cons(:)
type(problem) :: prob
real(kind=dp), allocatable :: a(:, :), b(:)
integer :: i
a = ref_matrix('cheb_in_A', 2)
b = ref('cheb_in_b')
xc = variable(2)
r = variable()
allocate (cons(7))
do i = 1, 6
   cons(i) = matmul(a(i, :), xc) + r*norm2(constant(a(i, :))) <= b(i)
end do
cons(7) = norm2(xc) <= 0.3_dp
prob = problem(maximize(r), cons)
call run('cheb', prob, [xc, r], cons)
end subroutine test_cheb

subroutine test_socax()
type(expr) :: x
type(constraint), allocatable :: cons(:)
type(problem) :: prob
x = variable(3, 4)
cons = [index(x, 1, 1) >= 1.0_dp, sum(x) == 2.0_dp]
prob = problem(minimize(sum(norm(x - ref_matrix('socax_in_C', 4), 2.0_dp, dim=1)) + &
   sum(norm(x, 2.0_dp, dim=2))), cons)
call run('socax', prob, [x], cons)
end subroutine test_socax

subroutine test_maxmin()
type(expr) :: x
type(constraint), allocatable :: cons(:)
type(problem) :: prob
x = variable(3, nonneg=.true.)
cons = [sum(x) == 1.0_dp]
prob = problem(maximize(min(matmul(ref_matrix('maxmin_in_A', 3), x)) - &
   0.01_dp*sum_squares(x)), cons)
call run('maxmin', prob, [x], cons)
end subroutine test_maxmin

subroutine test_geo()
type(expr) :: x
type(constraint), allocatable :: cons(:)
type(problem) :: prob
real(kind=dp), allocatable :: a(:)
a = ref('geo_in_a')
x = variable(3)
cons = [matmul(a, x) <= 1.0_dp, x >= 0.0_dp]
prob = problem(maximize(geo_mean(x, [1, 2, 3])), cons)
call run('geo', prob, [x], cons)
x = variable(3)
cons = [matmul(a, x) <= 1.0_dp]
prob = problem(maximize(geo_mean(x, [0.3_dp, 0.2_dp, 0.5_dp])), cons)
call run('geof', prob, [x], cons)
x = variable(3, 2)
cons = [sum(x, dim=1) <= [1.0_dp, 2.0_dp], x <= 1.5_dp]
prob = problem(maximize(sum(geo_mean(x, dim=1))), cons)
call run('geoax', prob, [x], cons)
end subroutine test_geo

subroutine test_tv()
type(expr) :: x
type(constraint), allocatable :: cons(:)
type(problem) :: prob
allocate (cons(0))
x = variable(12)
prob = problem(minimize(sum_squares(x - ref('tv1_in_y')) + 0.5_dp*tv(x)), cons)
call run('tv1', prob, [x], cons)
x = variable(4, 5)
prob = problem(minimize(sum_squares(x - ref_matrix('tv2_in_Y', 5)) + 0.3_dp*tv(x)), cons)
call run('tv2', prob, [x], cons)
end subroutine test_tv

subroutine test_pnorm()
type(expr) :: x
type(constraint), allocatable :: cons(:)
type(problem) :: prob
integer :: k
logical :: apx
character(len=3) :: name
do k = 1, 2
   apx = k == 1
   name = merge('pn ', 'pnx', apx)
   x = variable(3)
   cons = [sum(x) == 1.0_dp, pnorm(x, 1.5_dp, approx=apx) <= 2.0_dp]
   prob = problem(minimize(pnorm(matmul(ref_matrix('pn_in_A', 3), x) - ref('pn_in_b'), &
      3.0_dp, approx=apx)), cons)
   ! power cones: cvxpy's Clarabel solution is accurate to ~1e-4 only on x and the duals
   ! (flat objective); a solve with tolerances 1e-12 agrees with cvxfort to 1e-5
   call run(trim(name), prob, [x], cons, sol_tol=merge(stol, 1.0e-3_dp, apx))
end do
end subroutine test_pnorm

subroutine test_pnorm_concave()
type(expr) :: x
type(constraint), allocatable :: cons(:)
type(problem) :: prob
real(kind=dp), allocatable :: a(:)
integer :: k
logical :: apx
character(len=4) :: name
a = ref('pnc_in_a')
do k = 1, 2
   apx = k == 1
   name = merge('pnc ', 'pncx', apx)
   x = variable(4)
   cons = [matmul(a, x) <= 1.0_dp, x >= 0.0_dp]
   prob = problem(maximize(pnorm(x, 0.5_dp, approx=apx) + pnorm(x, -1.0_dp, approx=apx) - &
      0.01_dp*sum_squares(x)), cons)
   call run(trim(name), prob, [x], cons)
end do
x = variable(4)
cons = [matmul(a, x) <= 1.0_dp]
prob = problem(maximize(harmonic_mean(x) + 0.5_dp*sum(sqrt(x))), cons)
call run('hmean', prob, [x], cons)
end subroutine test_pnorm_concave

subroutine test_power()
type(expr) :: x
type(constraint), allocatable :: cons(:)
type(problem) :: prob
integer :: k
logical :: apx
character(len=4) :: name
do k = 1, 2
   apx = k == 1
   name = merge('pow ', 'powx', apx)
   x = variable(4)
   cons = [sum(x) <= 3.0_dp, power(index(x, 1), 2.5_dp, approx=apx) <= 2.0_dp]
   prob = problem(minimize(sum(power(x, 3.0_dp, approx=apx)) + &
      matmul(ref('pow_in_c'), power(x, -1.5_dp, approx=apx)) - &
      sum(power(x, 0.7_dp, approx=apx)) + sum(inv_pos(x))), cons)
   call run(trim(name), prob, [x], cons, sol_tol=merge(stol, 1.0e-3_dp, apx))
end do
end subroutine test_power

subroutine test_square()
type(expr) :: x
type(constraint), allocatable :: cons(:)
type(problem) :: prob
x = variable(3)
cons = [sum(square(x)) <= 2.0_dp, sqrt(index(x, 1) + 2.0_dp) >= 1.2_dp]
prob = problem(minimize(sum(square(matmul(ref_matrix('sq_in_A', 3), x) - ref('sq_in_b'))) + &
   square(index(x, 2))), cons)
call run('sq', prob, [x], cons)
end subroutine test_square

subroutine test_invprod()
type(expr) :: x
type(constraint), allocatable :: cons(:)
type(problem) :: prob
x = variable(3)
cons = [sum(x) <= 3.0_dp]
prob = problem(minimize(inv_prod(x) + 0.1_dp*sum(x)), cons)
call run('invprod', prob, [x], cons)
end subroutine test_invprod

subroutine test_pwl()
type(expr) :: x, y, obj
type(constraint), allocatable :: cons(:)
type(problem) :: prob
x = variable(5)
y = variable(5)
obj = norm1(x - ref('pwl_in_c1')) + sum(pos(y - ref('pwl_in_c2'))) + 2.0_dp*sum(neg_part(y)) &
   + max(x) - min(2.0_dp*y) + sum_largest(x, 2.5_dp) - sum_smallest(y, 2.0_dp) + &
   cvar(x - y, 0.6_dp) + norm_inf(x + y) + 0.1_dp*sum_squares(x) + 0.1_dp*sum_squares(y)
cons = [sum(x) + sum(y) == 1.0_dp, maximum([x, y, constant(ref('pwl_in_c3'))]) <= 2.0_dp, &
   minimum(x, y) >= -2.0_dp, scalene(x, 1.0_dp, 2.0_dp) <= 3.0_dp, ptp(y) <= 1.5_dp, &
   dotsort(x, [2.0_dp, 1.0_dp, 1.0_dp, -0.5_dp]) <= 2.0_dp, cummax(y) <= 2.0_dp, &
   abs(x - y) <= 1.5_dp]
prob = problem(minimize(obj), cons)
call run('pwl', prob, [x, y], cons)
end subroutine test_pwl

subroutine test_pwlax()
type(expr) :: x, obj
type(constraint), allocatable :: cons(:)
type(problem) :: prob
x = variable(3, 4)
obj = sum(max(x, dim=1)) - sum(min(x, dim=1)) + sum(sum_largest(x, 2.0_dp, dim=1)) + &
   sum(norm_inf(x, dim=2)) + sum(norm1(x, dim=1)) + sum(ptp(x, dim=2)) + &
   0.1_dp*sum_squares(x - ref_matrix('pwlax_in_C', 4))
cons = [cummax(x, dim=2) <= 2.0_dp, cummax(x, dim=1) <= 2.0_dp, sum(x) == 1.0_dp, &
   max(x, dim=1, keepdims=.true.) <= 3.0_dp, sum_smallest(x, 2.0_dp, dim=2) >= -3.0_dp]
prob = problem(minimize(obj), cons)
call run('pwlax', prob, [x], cons)
end subroutine test_pwlax

subroutine test_mnorm()
type(expr) :: x, obj
type(constraint), allocatable :: cons(:)
type(problem) :: prob
real(kind=dp), allocatable :: c(:, :)
c = ref_matrix('mnorm_in_C', 3)
x = variable(3, 3)
obj = norm(x - c, 'fro') + norm(x, 1.0_dp) + norm(x, pos_inf()) + &
   mixed_norm(x, 2.0_dp, 1.0_dp) + mixed_norm(x - c, 1.0_dp, pos_inf())
cons = [trace(x) == 1.0_dp]
prob = problem(minimize(obj), cons)
call run('mnorm', prob, [x], cons)
end subroutine test_mnorm

end program test_atoms_soc
