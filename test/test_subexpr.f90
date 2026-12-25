!> Tests of the structural subexpression cache of the canonicalization (cvf_canon, cvxpy's
!> reductions/subexpr_cache.py) against cvxpy 1.9.4 with CLARABEL (tools/ref_subexpr.py):
!> problems repeating subexpressions (built separately, so that the sharing is structural)
!> must give cvxpy's stuffed data (A, b, q, P, offset, cones: one set of auxiliary variables
!> and constraints per distinct subexpression) and solutions.
program test_subexpr
use cvf_kinds, only: dp
use cvf_sparse, only: csc_to_dense
use cvf_expression
use cvf_atoms_affine
use cvf_constraint
use cvf_atoms_quad
use cvf_atoms_exp
use cvf_atoms_norm
use cvf_atoms_pwl
use cvf_atoms_power
use cvf_problem
use cvf_canon, only: num_canonicalizations
use cvf_test_utils, only: load_reference, ref, ref_matrix, check, check_true, finish_tests
implicit none
real(kind=dp), parameter :: dtol = 1.0e-10_dp, stol = 2.0e-6_dp
real(kind=dp), allocatable :: a3m(:, :), b3(:), abig(:, :), bbig(:), a3(:), c2(:), pq(:, :), &
   pd(:, :), qv(:)

call load_reference('test/reference_subexpr.txt')
a3m = ref_matrix('in_A3', 2)
b3 = ref('in_b3')
abig = ref_matrix('in_Abig', 8)
bbig = ref('in_bbig')
a3 = ref('in_a3')
c2 = ref('in_c2')
pq = ref_matrix('in_Pq', 3)
pd = ref_matrix('in_Pd', 3)
qv = ref('in_qv')
call test_log2()
call test_ptp()
call test_norms()
call test_quad()
call test_affine()
call test_loggamma()
call test_params()
call finish_tests('test_subexpr')

contains

!> compare the problem data with cvxpy's, solve and compare the solution at the default
!> tolerances and at tolerances 1e-10.  Optimal values (and the variables at tolerances 1e-10)
!> agree to 2e-6; tol: of the variables at the default tolerances and of the duals (default
!> 2e-6; 1e-4 for exponential cones, whose solutions are accurate only to about sqrt(eps))
subroutine run(name, prob, vars, cons, ignore_dpp, tol)
character(len=*), intent(in) :: name
type(problem), intent(inout) :: prob
type(expr), intent(in) :: vars(:)
type(constraint), intent(in) :: cons(:)
logical, intent(in), optional :: ignore_dpp
real(kind=dp), intent(in), optional :: tol
type(problem_data) :: data
type(clarabel_settings) :: tight
real(kind=dp), allocatable :: dims(:), cf(:), a(:, :), p(:, :)
real(kind=dp) :: st
integer :: n, m, k
logical :: ign
ign = .false.
if (present(ignore_dpp)) ign = ignore_dpp
st = stol
if (present(tol)) st = tol
call prob%get_problem_data(data, ignore_dpp=ign)
dims = ref(name//'_dims')
n = nint(dims(1))
m = nint(dims(2))
call check_true(name//' dims', size(data%q) == n .and. size(data%b) == m)
if (size(data%q) /= n .or. size(data%b) /= m) then
   write (*, '(a,4i6)') '   got n, m / expected: ', size(data%q), size(data%b), n, m
   return
end if
a = csc_to_dense(data%a)
call check(name//' A', reshape(transpose(a), [m*n]), atol=dtol, rtol=dtol, &
   expected=reshape(transpose(ref_matrix(name//'_A', n)), [m*n]))
p = csc_to_dense(data%p)
call check(name//' P', reshape(p, [n*n]), atol=dtol, rtol=dtol, &
   expected=reshape(ref_matrix(name//'_P', n), [n*n]))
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
call prob%solve(ignore_dpp=ign)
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
tight%verbose = .false.
tight%tol_gap_abs = 1.0e-10_dp
tight%tol_gap_rel = 1.0e-10_dp
tight%tol_feas = 1.0e-10_dp
tight%max_iter = 500
call prob%solve(settings=tight, ignore_dpp=ign)
call check_true(name//' tight status '//prob%status, prob%status == 'optimal')
call check(name//' tight value', [prob%value], atol=stol, rtol=stol, &
   expected=ref(name//'_tvalue'))
! cvxpy's tight solve goes through Clarabel's warm-start update of the first solver; the
! solutions of the exponential cone problem (affine) agree to tol only
do k = 1, size(vars)
   call check(name//' tight x'//itoa(k), vars(k)%value_vec(), atol=st, rtol=st, &
      expected=ref(name//'_tx'//itoa(k)))
end do
do k = 1, size(cons)
   call check(name//' tight dual'//itoa(k), cons(k)%dual_vec(), atol=st, rtol=st, &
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

! ---------------------------------------------------------------------------------------

!> log(x) twice in the objective and once in a constraint
subroutine test_log2()
type(expr) :: x
type(constraint), allocatable :: cons(:)
type(problem) :: prob
x = variable(3)
cons = [sum(x) == 3.0_dp, log(x) >= -1.0_dp, index(x, 1) <= 0.5_dp]
prob = problem(maximize(sum(log(x)) + sum(log(x))), cons)
call run('log2', prob, [x], cons, tol=1.0e-4_dp)
end subroutine test_log2

!> min(y) in the objective and inside ptp(y) in a constraint
subroutine test_ptp()
type(expr) :: y
type(constraint), allocatable :: cons(:)
type(problem) :: prob
y = variable(4)
cons = [ptp(y) <= 1.0_dp, sum(y) == 2.0_dp, y <= [0.2_dp, 10.0_dp, 10.0_dp, 10.0_dp]]
prob = problem(maximize(min(y) - 0.1_dp*sum_squares(y)), cons)
call run('ptp', prob, [y], cons)
end subroutine test_ptp

!> norms repeated in the objective and constraints, with small and large constant data
subroutine test_norms()
type(expr) :: x
type(constraint), allocatable :: cons(:)
type(problem) :: prob
x = variable(2)
cons = [norm(matmul(a3m, x) - b3, 2.0_dp) <= 5.0_dp, norm(x, 1.0_dp) <= 3.0_dp]
prob = problem(minimize(norm(matmul(a3m, x) - b3, 2.0_dp) + norm(x, 1.0_dp)), cons)
call run('norms', prob, [x], cons)
x = variable(8)
cons = [norm(matmul(abig, x) - bbig, 2.0_dp) <= 10.0_dp, norm(x, 1.0_dp) <= 2.0_dp]
prob = problem(minimize(norm(matmul(abig, x) - bbig, 2.0_dp) + 0.1_dp*norm(x, 1.0_dp)), &
   cons)
call run('normbig', prob, [x], cons)
end subroutine test_norms

!> quad_form, sum_squares and huber repeated: quadratic path in the objective, conic path
!> in the constraints
subroutine test_quad()
type(expr) :: x, obj
type(constraint), allocatable :: cons(:)
type(problem) :: prob
x = variable(3)
cons = [quad_form(x, pd) <= 2.0_dp, quad_form(x, pd) + sum(x) <= 3.0_dp, &
   sum_squares(x - a3) + sum_squares(x - a3) <= 4.0_dp]
obj = quad_form(x, pq) + 0.5_dp*quad_form(x, pq) + sum_squares(x - a3) &
   + sum_squares(x - a3) + 0.2_dp*quad_form(x, pd) + matmul(qv, x)
prob = problem(minimize(obj), cons)
call run('qf', prob, [x], cons)
x = variable(3)
cons = [sum(huber(x - a3)) <= 3.0_dp, huber(x - a3) <= 2.0_dp]
prob = problem(minimize(sum(huber(x - a3)) + sum(huber(x - a3)) - sum(x)), cons)
call run('huber', prob, [x], cons)
end subroutine test_quad

!> repeated affine subtrees under exp, abs and cumsum
subroutine test_affine()
type(expr) :: x
type(constraint), allocatable :: cons(:)
type(problem) :: prob
x = variable(2)
cons = [exp(matmul(a3m, x) + b3) <= 5.0_dp, sum(abs(x - c2)) <= 2.0_dp, &
   abs(x - c2) <= 1.5_dp, cumsum(x) <= 2.0_dp, cumsum(x) >= -2.0_dp]
prob = problem(minimize(sum(exp(matmul(a3m, x) + b3)) - sum(x)), cons)
call run('affine', prob, [x], cons, tol=1.0e-4_dp)
end subroutine test_affine

!> loggamma (two log(x) inside) and a separate log(x)
subroutine test_loggamma()
type(expr) :: x
type(constraint), allocatable :: cons(:)
type(problem) :: prob
x = variable(2)
cons = [sum(x) == 5.0_dp]
prob = problem(minimize(sum(loggamma(x)) - sum(log(x))), cons)
call run('lgam', prob, [x], cons, tol=1.0e-4_dp)
end subroutine test_loggamma

!> parameters: keyed by id in the DPP path (p and q with equal values are not shared), by
!> value with ignore_dpp (shared); new parameter values re-use the canonicalization
subroutine test_params()
type(expr) :: x, p, q, r
type(constraint), allocatable :: cons(:)
type(problem) :: prob
integer :: nc
x = variable(2)
p = parameter(2)
q = parameter(2)
r = parameter(nonneg=.true.)
call p%set_value([1.0_dp, -0.5_dp])
call q%set_value([1.0_dp, -0.5_dp])
call r%set_value(2.0_dp)
call build_param_problem(x, p, q, r, cons, prob)
call check_true('dpp is_dpp', prob%is_dpp())
call run('dpp', prob, [x], cons, tol=1.0e-4_dp)
call build_param_problem(x, p, q, r, cons, prob)
call run('dppi', prob, [x], cons, ignore_dpp=.true., tol=1.0e-4_dp)
call build_param_problem(x, p, q, r, cons, prob)
call prob%solve()
nc = num_canonicalizations()
call p%set_value(ref('in_pv2'))
call q%set_value(ref('in_qv2'))
call r%set_value(3.0_dp)
call run('dpp2', prob, [x], cons, tol=1.0e-4_dp)
call check_true('dpp2 not canonicalized again', num_canonicalizations() == nc)
end subroutine test_params

!> the parametrized problem of test_params, built anew
subroutine build_param_problem(x, p, q, r, cons, prob)
type(expr), intent(in) :: x, p, q, r
type(constraint), allocatable, intent(out) :: cons(:)
type(problem), intent(out) :: prob
cons = [norm(x - p, 2.0_dp) <= 1.0_dp, norm(x - q, 2.0_dp) <= 1.5_dp, sum(x) == 1.0_dp]
prob = problem(minimize(norm(x - p, 2.0_dp) + norm(x - q, 2.0_dp) - sum(log(x + r)) &
   - sum(log(x + r))), cons)
end subroutine build_param_problem

end program test_subexpr
