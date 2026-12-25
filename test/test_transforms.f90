!> Tests of the transforms (cvf_transforms: scalarize and indicator) against cvxpy 1.9.4 with
!> CLARABEL (tools/ref_transforms.py): the sense of the scalarized objective, the stuffed data
!> (A, b, q, P, offset, cones) and the solutions.
program test_transforms
use cvxfort
use cvf_sparse, only: csc_to_dense
use cvf_test_utils, only: load_reference, ref, ref_matrix, check, check_true, finish_tests
implicit none
real(kind=dp), parameter :: dtol = 1.0e-10_dp, stol = 2.0e-6_dp
real(kind=dp), allocatable :: a(:, :), b(:), c(:)

call load_reference('test/reference_transforms.txt')
a = ref_matrix('in_A', 3)
b = ref('in_b')
c = ref('in_c')
call test_weighted_sum()
call test_max_lse()
call test_targets()
call test_indicator()
call test_objective_arithmetic()
call finish_tests('test_transforms')

contains

!> compare the sense, the problem data with cvxpy's, solve and compare the solution at the
!> default tolerances and (where cvxpy's solve is optimal there) at tolerances 1e-10;
!> inaccurate_ok: accept optimal_inaccurate at tolerances 1e-10 (exponential cones)
subroutine run(name, obj, vars, cons, tol, inaccurate_ok)
character(len=*), intent(in) :: name
type(objective), intent(in) :: obj
type(expr), intent(in) :: vars(:)
type(constraint), intent(in) :: cons(:)
real(kind=dp), intent(in), optional :: tol
logical, intent(in), optional :: inaccurate_ok
type(problem) :: prob
type(problem_data) :: data
type(clarabel_settings) :: tight
real(kind=dp), allocatable :: dims(:), cf(:), am(:, :), p(:, :), sense(:), ts(:)
real(kind=dp) :: st
integer :: n, m, k
st = stol
if (present(tol)) st = tol
sense = ref(name//'_sense')
call check_true(name//' sense', obj%sense == nint(sense(1)))
prob = problem(obj, cons)
call prob%get_problem_data(data)
dims = ref(name//'_dims')
n = nint(dims(1))
m = nint(dims(2))
call check_true(name//' dims', size(data%q) == n .and. size(data%b) == m)
if (size(data%q) /= n .or. size(data%b) /= m) then
   write (*, '(a,4i6)') '   got n, m / expected: ', size(data%q), size(data%b), n, m
   return
end if
am = csc_to_dense(data%a)
call check(name//' A', reshape(transpose(am), [m*n]), atol=dtol, rtol=dtol, &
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
call prob%solve(verbose=.false.)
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
ts = ref(name//'_tstatus')
if (nint(ts(1)) /= 1) return
tight%verbose = .false.
tight%tol_gap_abs = 1.0e-10_dp
tight%tol_gap_rel = 1.0e-10_dp
tight%tol_feas = 1.0e-10_dp
tight%max_iter = 500
call prob%solve(settings=tight)
if (present(inaccurate_ok)) then
   call check_true(name//' tight status '//prob%status, prob%status == 'optimal' .or. &
      (inaccurate_ok .and. prob%status == 'optimal_inaccurate'))
else
   call check_true(name//' tight status '//prob%status, prob%status == 'optimal')
end if
call check(name//' tight value', [prob%value], atol=stol, rtol=stol, &
   expected=ref(name//'_tvalue'))
do k = 1, size(vars)
   call check(name//' tight x'//itoa(k), vars(k)%value_vec(), atol=stol, rtol=stol, &
      expected=ref(name//'_tx'//itoa(k)))
end do
end subroutine run

integer function cone_dim(cs)
use cvf_clarabel, only: cone_spec
type(cone_spec), intent(in) :: cs
cone_dim = cs%dim
if (cs%kind == 4 .or. cs%kind == 5) cone_dim = 3
end function cone_dim

function itoa(i) result(s)
integer, intent(in) :: i
character(len=:), allocatable :: s
character(len=12) :: buf
write (buf, '(i0)') i
s = trim(buf)
end function itoa

! ---------------------------------------------------------------------------------------

subroutine test_weighted_sum()
type(expr) :: x
type(constraint), allocatable :: cons(:)
x = variable(3)
cons = [x >= -1.0_dp]
call run('ws', weighted_sum([minimize(sum_squares(matmul(a, x) - b)), &
   minimize(norm(x, 1.0_dp))], [1.0_dp, 0.5_dp]), [x], cons)
x = variable(3)
cons = [sum(x) <= 1.0_dp]
call run('wsmix', weighted_sum([minimize(norm(matmul(a, x) - b, 2.0_dp)), &
   maximize(sum(log(x + 2.0_dp)))], [1.0_dp, -0.3_dp]), [x], cons, tol=1.0e-4_dp, &
   inaccurate_ok=.true.)
end subroutine test_weighted_sum

subroutine test_max_lse()
type(expr) :: x
type(constraint), allocatable :: cons(:)
x = variable(3)
cons = [x <= 2.0_dp]
call run('smax', scalarize_max([minimize(sum_squares(matmul(a, x) - b)), &
   minimize(norm(x - 1.0_dp, 2.0_dp)), maximize(-abs(index(x, 1) + index(x, 2)))], &
   [1.0_dp, 2.0_dp, -1.5_dp]), [x], cons, tol=1.0e-5_dp)
x = variable(3)
cons = [x >= -1.0_dp, x <= 1.0_dp]
call run('slse', scalarize_log_sum_exp([minimize(sum_squares(matmul(a, x) - b)), &
   minimize(norm(x, 1.0_dp))], [1.0_dp, 0.5_dp], gamma=2.0_dp), [x], cons, tol=1.0e-4_dp)
end subroutine test_max_lse

subroutine test_targets()
type(expr) :: x
type(constraint), allocatable :: cons(:)
x = variable(3)
cons = [norm(x, 2.0_dp) <= 2.0_dp]
call run('tp', targets_and_priorities([minimize(sum_squares(matmul(a, x) - b)), &
   maximize(matmul(c, x)), minimize(norm(x, 1.0_dp))], [1.0_dp, -0.5_dp, 2.0_dp], &
   [0.5_dp, 1.0_dp, 0.8_dp]), [x], cons, tol=1.0e-5_dp)
x = variable(3)
cons = [x >= -2.0_dp]
call run('tpl', targets_and_priorities([minimize(sum_squares(matmul(a, x) - b)), &
   minimize(norm(x, 1.0_dp))], [1.0_dp, 3.0_dp], [1.0_dp, 0.5_dp], limits=[6.0_dp, 1.5_dp], &
   off_target=1.0e-3_dp), [x], cons, tol=1.0e-5_dp)
x = variable(3)
cons = [sum(x) <= 2.0_dp, x <= 1.5_dp]
call run('tpmax', targets_and_priorities([maximize(sum(log(x + 1.0_dp))), &
   maximize(matmul(c, x))], [1.0_dp, 0.2_dp], [0.5_dp, 1.0_dp], &
   limits=[-1.0_dp, -2.0_dp]), [x], cons, tol=1.0e-4_dp)
end subroutine test_targets

subroutine test_indicator()
type(expr) :: x, ind
type(constraint), allocatable :: cons(:)
real(kind=dp) :: v(3), r(1)
integer :: k
x = variable(3)
cons = [x <= 0.8_dp]
ind = indicator([norm(x, 2.0_dp) <= 1.0_dp, x >= -0.5_dp, sum(x) == 0.2_dp])
call check_true('indicator convex', ind%is_convex() .and. .not. ind%is_concave())
call check_true('indicator nonneg', ind%is_nonneg())
call run('ind', minimize(matmul(c, x) + ind), [x], cons)
do k = 1, 3
   select case (k)
   case (1)
      v = ref('indv_x')
   case (2)
      v = [2.0_dp, 0.0_dp, 0.0_dp]
   case default
      v = [0.2_dp, 0.0_dp, 0.0_dp]
   end select
   call x%set_value(v)
   r = ref('indv_'//itoa(k))
   if (nint(r(1)) == 1) then
      call check_true('indicator value '//itoa(k), ind%value_scalar() > huge(1.0_dp))
   else
      call check('indicator value '//itoa(k), [ind%value_scalar()], atol=0.0_dp, &
         expected=r)
   end if
end do
end subroutine test_indicator

!> cvxpy's Objective arithmetic: -obj, obj*w, w*obj, obj/w, obj - obj
subroutine test_objective_arithmetic()
type(expr) :: x
type(objective) :: o
x = variable(2)
o = -minimize(sum(x))
call check_true('-Minimize is Maximize', o%sense == -1)
o = maximize(sum(x))*(-2.0_dp)
call check_true('Maximize*(-2) is Minimize', o%sense == 1)
o = 2.0_dp*maximize(sum(x))
call check_true('2*Maximize is Maximize', o%sense == -1)
o = minimize(sum(x))/(-4.0_dp)
call check_true('Minimize/(-4) is Maximize', o%sense == -1)
o = minimize(sum(x)) - maximize(sum(x))
call check_true('Minimize - Maximize is Minimize', o%sense == 1)
end subroutine test_objective_arithmetic

end program test_transforms
