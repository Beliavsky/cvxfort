!> Tests of the modeling core against cvxpy 1.9.4 with CLARABEL (tools/ref_core.py): the
!> stuffed problem data (A, b, q, P, offset, cones) of get_problem_data, statuses, optimal
!> values, variable values and dual values; plus the DCP analysis and numeric evaluation.
program test_core
use cvf_kinds, only: dp, pos_inf, neg_inf
use cvf_sparse, only: csc_to_dense
use cvf_expression
use cvf_atoms_affine
use cvf_constraint
use cvf_atoms_quad
use cvf_problem
use cvf_test_utils, only: load_reference, ref, ref_matrix, check, check_true, finish_tests
implicit none
real(kind=dp), parameter :: dtol = 1.0e-10_dp, stol = 2.0e-6_dp

call load_reference('test/reference_core.txt')
call test_dcp()
call test_numeric()
call test_errors()
call test_diet()
call test_transp()
call test_bounds()
call test_eqlp()
call test_lsq()
call test_qp()
call test_qp2()
call test_mat()
call test_stack()
call test_sym()
call test_psdvar()
call test_maxlp()
call test_infeasible_unbounded()
call test_soc()
call test_psd()
call test_cones()
call test_ssq()
call test_qf_constraints()
call test_misc()
call test_param()
call finish_tests('test_core')

contains

!> compare the problem data, solve, compare the solution
subroutine run(name, prob, vars, cons, compare_data, dual_tol)
character(len=*), intent(in) :: name
type(problem), intent(inout) :: prob
type(expr), intent(in) :: vars(:)
type(constraint), intent(in) :: cons(:)
logical, intent(in), optional :: compare_data
real(kind=dp), intent(in), optional :: dual_tol
real(kind=dp) :: dt
type(problem_data) :: data
real(kind=dp), allocatable :: dims(:), cf(:), a(:, :), p(:, :)
integer :: n, m, k, code, ref_code
logical :: cmp
dt = stol
if (present(dual_tol)) dt = dual_tol
cmp = .true.
if (present(compare_data)) cmp = compare_data
call prob%get_problem_data(data)
dims = ref(name//'_dims')
n = nint(dims(1))
m = nint(dims(2))
call check_true(name//' dims', size(data%q) == n .and. size(data%b) == m)
if (size(data%q) /= n .or. size(data%b) /= m) then
   write (*, '(a,4i5)') '   got n, m / expected: ', size(data%q), size(data%b), n, m
   return
end if
if (cmp) then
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
end if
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
select case (prob%status)
case ('optimal')
   code = 1
case ('infeasible')
   code = 2
case ('unbounded')
   code = 3
case ('optimal_inaccurate')
   code = 4
case default
   code = 0
end select
ref_code = nint(sum(ref(name//'_status')))
call check_true(name//' status '//prob%status, code == ref_code)
if (ref_code == 2 .or. ref_code == 3) then
   call check_true(name//' infinite value', &
      (sum(ref(name//'_value')) > 0 .and. prob%value == pos_inf()) .or. &
      (sum(ref(name//'_value')) < 0 .and. prob%value == neg_inf()))
   call check_true(name//' no values', all(vars(1)%value_vec() /= vars(1)%value_vec()))
   return
end if
call check(name//' value', [prob%value], atol=stol, rtol=stol, expected=ref(name//'_value'))
do k = 1, size(vars)
   call check(name//' x'//char(48 + k), vars(k)%value_vec(), atol=stol, rtol=stol, &
      expected=ref(name//'_x'//char(48 + k)))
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

function ones(n) result(v)
integer, intent(in) :: n
real(kind=dp) :: v(n)
v = 1.0_dp
end function ones

! ---------------------------------------------------------------------------------------

subroutine test_dcp()
type(expr) :: x, y, a, e
x = variable(3, name='x')
y = variable(3, nonneg=.true.)
a = constant(reshape([1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp], [2, 2]))
call check_true('variable affine', x%is_affine() .and. .not. x%is_constant())
call check_true('nonneg sign', y%sign() == 'NONNEGATIVE' .and. x%sign() == 'UNKNOWN')
call check_true('constant', a%is_constant() .and. a%is_nonneg())
e = 2.0_dp*x - y + 1.0_dp
call check_true('affine sum', e%curvature() == 'AFFINE' .and. e%rows() == 3)
e = sum_squares(x)
call check_true('sum_squares convex', e%curvature() == 'CONVEX' .and. e%is_nonneg())
e = (-1.0_dp)*sum_squares(x) + sum(x)
call check_true('neg sum_squares concave', e%curvature() == 'CONCAVE')
e = sum_squares(x) - sum_squares(y)
call check_true('difference not DCP', .not. e%is_dcp())
e = x*y
call check_true('product not DCP', .not. e%is_dcp())
e = quad_form(x, reshape([2.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, &
   0.0_dp, 3.0_dp], [3, 3]))
call check_true('quad_form convex', e%is_convex() .and. e%is_quadratic())
call check_true('x is quadratic', x%is_quadratic())
e = transpose(x)
call check_true('transpose shape', e%rows() == 1 .and. e%cols() == 3)
e = matmul(x, transpose(x))
call check_true('outer product of variables not DCP', .not. e%is_dcp())
call check_true('outer shape', e%rows() == 3 .and. e%cols() == 3)
e = x .mm. y
call check_true('inner product of vectors is scalar', e%size() == 1)
call check_true('constraint dcp', con_is_dcp(sum_squares(x) <= 1.0_dp))
call check_true('constraint not dcp', .not. con_is_dcp(sum_squares(x) >= 1.0_dp))
end subroutine test_dcp

subroutine test_numeric()
type(expr) :: x, m, e
real(kind=dp) :: xv(3), mv(2, 3), dm(4, 4)
xv = [1.0_dp, -2.0_dp, 3.0_dp]
mv = reshape([1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp, 6.0_dp], [2, 3])
x = variable(3)
m = variable(2, 3)
call x%set_value(xv)
call m%set_value(mv)
e = matmul(m, x)
call check('matmul value', e%value_vec(), expected=matmul(mv, xv))
e = sum(m, dim=1)
call check('sum dim 1', e%value_vec(), expected=sum(mv, dim=1))
e = sum(m, dim=2)
call check('sum dim 2', e%value_vec(), expected=sum(mv, dim=2))
e = cumsum(x)
call check('cumsum', e%value_vec(), expected=[1.0_dp, -1.0_dp, 2.0_dp])
e = conv([1.0_dp, 2.0_dp], x)
call check('conv', e%value_vec(), expected=[1.0_dp, 0.0_dp, -1.0_dp, 6.0_dp])
e = kron(reshape([1.0_dp, 2.0_dp], [1, 2]), m)
call check('kron', e%value_vec(), expected=[reshape(mv, [6]), 2*reshape(mv, [6])])
e = slice(m, 1, 2, 2, 3)
call check('slice', e%value_vec(), expected=reshape(mv(1:2, 2:3), [4]))
e = index(m, [2], [1, 3])
call check('index vectors', e%value_vec(), expected=[mv(2, 1), mv(2, 3)])
e = sum_squares(x)
call check('sum_squares value', [e%value_scalar()], expected=[14.0_dp])
e = upper_tri(matmul(transpose(m), m))
call check('upper_tri', e%value_vec(), expected=[dot_product(mv(:, 1), mv(:, 2)), &
   dot_product(mv(:, 1), mv(:, 3)), dot_product(mv(:, 2), mv(:, 3))])
e = diag(x, 1)
dm = 0.0_dp
dm(1, 2) = 1.0_dp
dm(2, 3) = -2.0_dp
dm(3, 4) = 3.0_dp
call check('diag offset', e%value_vec(), expected=reshape(dm, [16]))
end subroutine test_numeric

subroutine test_errors()
type(expr) :: x
type(problem) :: prob
integer :: stat
x = variable(2)
prob = problem(minimize(-sum_squares(x)), [x >= 0.0_dp])
call check_true('is_dcp false', .not. prob%is_dcp())
call prob%solve(stat=stat)
call check_true('not DCP raises', stat /= 0)
end subroutine test_errors

subroutine test_diet()
real(kind=dp), parameter :: content(3, 4) = reshape([65.0_dp, 8.0_dp, 1.0_dp, 150.0_dp, &
   8.0_dp, 8.0_dp, 110.0_dp, 7.0_dp, 9.0_dp, 160.0_dp, 4.0_dp, 0.5_dp], [3, 4])
type(expr) :: x
type(constraint), allocatable :: cons(:)
type(problem) :: prob
x = variable(4, nonneg=.true.)
cons = [matmul(content, x) >= [2000.0_dp, 55.0_dp, 20.0_dp], x <= 10.0_dp]
prob = problem(minimize(matmul([2.0_dp, 3.5_dp, 8.0_dp, 1.5_dp], x)), cons)
call run('diet', prob, [x], cons)
end subroutine test_diet

subroutine test_transp()
type(expr) :: x
type(constraint), allocatable :: cons(:)
type(problem) :: prob
x = variable(3, 4, nonneg=.true.)
cons = [sum(x, dim=2) <= ref('transp_in_supply'), sum(x, dim=1) == ref('transp_in_demand')]
prob = problem(minimize(sum(ref_matrix('transp_in_C', 4)*x)), cons)
call run('transp', prob, [x], cons)
end subroutine test_transp

subroutine test_bounds()
type(expr) :: x, y
type(constraint), allocatable :: cons(:)
type(problem) :: prob
x = variable(5, lb=[-1.0_dp, neg_inf(), 0.0_dp, -2.0_dp, neg_inf()], &
   ub=[1.0_dp, 2.0_dp, pos_inf(), 3.0_dp, 4.0_dp])
y = variable(2, lb=[-1.0_dp], ub=[1.0_dp])
cons = [sum(x) + sum(y) == 1.0_dp, index(x, 2) >= -3.0_dp, index(x, 5) >= -1.0_dp]
prob = problem(minimize(matmul(ref('bounds_in_c'), x) + matmul([1.0_dp, -1.0_dp], y)), cons)
call run('bounds', prob, [x, y], cons)
end subroutine test_bounds

subroutine test_eqlp()
type(expr) :: x
type(constraint), allocatable :: cons(:)
type(problem) :: prob
x = variable(6)
cons = [matmul(ref_matrix('eqlp_in_A', 6), x) == ref('eqlp_in_b'), x >= 0.0_dp, &
   x <= 5.0_dp]
prob = problem(minimize(matmul(ref('eqlp_in_c'), x)), cons)
call run('eqlp', prob, [x], cons)
end subroutine test_eqlp

subroutine test_lsq()
type(expr) :: x
type(constraint), allocatable :: cons(:)
type(problem) :: prob
x = variable(4)
cons = [sum(x) <= 1.0_dp]
prob = problem(minimize(sum_squares(matmul(ref_matrix('lsq_in_A', 4), x) - &
   ref('lsq_in_b'))), cons)
call run('lsq', prob, [x], cons)
end subroutine test_lsq

subroutine test_qp()
type(expr) :: x
type(constraint), allocatable :: cons(:)
type(problem) :: prob
x = variable(4)
cons = [sum(x) == 1.0_dp, x >= 0.0_dp]
prob = problem(minimize(quad_form(x, ref_matrix('qp_in_P', 4)) + &
   matmul(ref('qp_in_q'), x)), cons)
call run('qp', prob, [x], cons)
end subroutine test_qp

subroutine test_qp2()
type(expr) :: x
type(constraint), allocatable :: cons(:)
type(problem) :: prob
x = variable(3)
cons = [matmul(ref_matrix('qp2_in_G', 3), x) <= ref('qp2_in_h')]
prob = problem(maximize((-0.5_dp)*sum_squares(x) - quad_form(matmul(ref_matrix('qp2_in_B', &
   3), x), ref_matrix('qp2_in_Q', 2)) + matmul(ones(3), x)), cons)
call run('qp2', prob, [x], cons)
end subroutine test_qp2

subroutine test_mat()
type(expr) :: x
type(constraint), allocatable :: cons(:)
type(problem) :: prob
x = variable(3, 4)
cons = [x >= -1.0_dp, x <= 2.0_dp, slice(x, 1, 1) + slice(x, 2, 2) >= 0.5_dp, &
   matmul(transpose(x), ones(3)) <= 3.0_dp, &
   slice(x, 2, 3, 2, 3) == reshape([0.5_dp, 1.0_dp, 0.25_dp, -0.5_dp], [2, 2]), &
   index(x, 3, 4) <= 0.0_dp, trace(slice(x, 1, 3, 1, 3)) >= 1.0_dp, &
   index(reshape(x, [6, 2]), 6, 2) >= -0.5_dp, index(vec(x), 1) <= 1.5_dp]
prob = problem(minimize(sum(ref_matrix('mat_in_D', 4)*x) + index(x, 3, 1)), cons)
call run('mat', prob, [x], cons)
end subroutine test_mat

subroutine test_stack()
type(expr) :: x, y, z, blocks(2, 2)
type(constraint), allocatable :: cons(:)
type(problem) :: prob
x = variable(3)
y = variable(2)
z = variable(2, 2)
blocks(1, 1) = z
blocks(1, 2) = constant(reshape([0.0_dp, 0.0_dp], [2, 1]))
blocks(2, 1) = constant(reshape([1.0_dp, 1.0_dp], [1, 2]))
blocks(2, 2) = reshape(index(x, 1), [1, 1])
cons = [vstack([x, y]) >= -1.0_dp, vstack([x, y]) <= 1.0_dp, &
   vstack([z, constant(reshape([1.0_dp, 1.0_dp], [1, 2]))]) <= 2.0_dp, &
   hstack([z, transpose(z)]) >= -2.0_dp, bmat(blocks) >= -0.5_dp]
prob = problem(minimize(matmul(ref('stack_in_c'), vstack([x, y])) + sum(z)), cons)
call run('stack', prob, [x, y, z], cons)
end subroutine test_stack

subroutine test_sym()
type(expr) :: s
type(constraint), allocatable :: cons(:)
type(problem) :: prob
s = variable(3, 3, symmetric=.true.)
cons = [diag(s) == 1.0_dp, s >= -1.0_dp, s <= 1.0_dp]
prob = problem(minimize(trace(matmul(ref_matrix('sym_in_C', 3), s))), cons)
call run('sym', prob, [s], cons)
end subroutine test_sym

subroutine test_psdvar()
type(expr) :: s
type(constraint), allocatable :: cons(:)
type(problem) :: prob
s = variable(3, 3, psd=.true.)
cons = [trace(s) == 1.0_dp]
prob = problem(minimize(trace(matmul(ref_matrix('sym_in_C', 3), s))), cons)
call run('psdvar', prob, [s], cons)
end subroutine test_psdvar

subroutine test_maxlp()
type(expr) :: x
type(constraint), allocatable :: cons(:)
type(problem) :: prob
x = variable(4)
cons = [matmul(ref_matrix('maxlp_in_A', 4), x) <= ref('maxlp_in_b'), x >= 0.0_dp]
prob = problem(maximize(matmul(ref('maxlp_in_c'), x)), cons)
call run('maxlp', prob, [x], cons)
end subroutine test_maxlp

subroutine test_infeasible_unbounded()
type(expr) :: x
type(constraint), allocatable :: cons(:)
type(problem) :: prob
x = variable(2)
cons = [x >= 1.0_dp, sum(x) <= 1.0_dp]
prob = problem(minimize(sum(x)), cons)
call run('infeas', prob, [x], cons)
x = variable(2)
cons = [x <= 1.0_dp]
prob = problem(minimize(sum(x)), cons)
call run('unbnd', prob, [x], cons)
x = variable()
cons = [x >= 0.0_dp]
prob = problem(maximize(x), cons)
call run('unbndmax', prob, [x], cons)
end subroutine test_infeasible_unbounded

subroutine test_soc()
type(expr) :: x, y
type(constraint), allocatable :: cons(:)
type(problem) :: prob
x = variable(3)
y = variable(2, 3)
cons = [soc(constant(1.0_dp), x), index(x, 1) >= -0.5_dp, &
   soc(constant([1.0_dp, 2.0_dp, 3.0_dp]), y, axis=0), soc(slice(x, 1, 2) + 2.0_dp, y, axis=1)]
prob = problem(minimize(matmul(ref('soc_in_c'), x) + sum(y)), cons)
call run('soc', prob, [x, y], cons)
end subroutine test_soc

subroutine test_psd()
type(expr) :: x
type(constraint), allocatable :: cons(:)
type(problem) :: prob
x = variable(2, 2)
cons = [x == transpose(x), psd(x), trace(x) == 1.0_dp, index(x, 1, 2) >= -0.2_dp]
prob = problem(minimize(trace(matmul(reshape([1.0_dp, 0.3_dp, 0.3_dp, 2.0_dp], [2, 2]), &
   x))), cons)
call run('psd', prob, [x], cons)
end subroutine test_psd

subroutine test_cones()
type(expr) :: x, y, z
type(constraint), allocatable :: cons(:)
type(problem) :: prob
x = variable(2)
z = variable(2)
cons = [expcone(x, constant(ones(2)), z), z <= [2.0_dp, 3.0_dp]]
prob = problem(maximize(sum(x)), cons)
! Clarabel takes one iteration more than the Python version on this problem (see
! test_clarabel), so the duals agree to about 1e-4 only
call run('expc', prob, [x, z], cons, dual_tol=1.0e-3_dp)
x = variable(2)
y = variable(2)
z = variable(2)
cons = [powcone3d(x, y, z, [0.3_dp, 0.6_dp]), x <= 2.0_dp, y <= 3.0_dp]
prob = problem(maximize(sum(z)), cons)
call run('powc', prob, [x, y, z], cons, dual_tol=1.0e-3_dp)
end subroutine test_cones

subroutine test_ssq()
type(expr) :: x
type(constraint), allocatable :: cons(:)
type(problem) :: prob
x = variable(3)
cons = [sum_squares(x) <= 1.0_dp, quad_form(x, reshape([1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
   2.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 3.0_dp], [3, 3])) <= 1.5_dp]
prob = problem(minimize(matmul(ref('ssq_in_c'), x)), cons)
call run('ssq', prob, [x], cons)
end subroutine test_ssq

!> quad_form in constraints with non-diagonal P (cvxpy's LDL decomposition, decomp_quad)
subroutine test_qf_constraints()
type(expr) :: x
type(constraint), allocatable :: cons(:)
type(problem) :: prob
real(kind=dp) :: c(3)
c = ref('qfc_in_c')
x = variable(3)
cons = [quad_form(x, ref_matrix('qfc_in_Ppd', 3)) <= 1.5_dp, &
   quad_form(x - 0.5_dp, ref_matrix('qfc_in_Pq', 3)) <= 2.0_dp]
prob = problem(minimize(matmul(c, x)), cons)
call run('qfpd', prob, [x], cons)
x = variable(3)
cons = [quad_form(x, ref_matrix('qfc_in_Psing', 3)) <= 1.0_dp, x >= -1.0_dp, x <= 1.0_dp]
prob = problem(minimize(matmul(c, x)), cons)
call run('qfsing', prob, [x], cons)
x = variable(3)
cons = [quad_form(x + 0.25_dp, ref_matrix('qfc_in_N', 3)) >= -2.0_dp]
prob = problem(maximize(matmul(c, x)), cons)
call run('qfnsd', prob, [x], cons)
end subroutine test_qf_constraints

subroutine test_misc()
real(kind=dp) :: k(2, 2)
type(expr) :: u, v, p, w
type(constraint), allocatable :: cons(:)
type(problem) :: prob
k = ref_matrix('misc_in_K', 2)
u = variable(2, 1)
v = variable(3, nonpos=.true.)
p = parameter(3)
call p%set_value([0.5_dp, -0.25_dp, 1.0_dp])
w = variable(3, 3)
cons = [kron(k, u) <= 1.0_dp, kron(u, k) >= -1.0_dp, conv([1.0_dp, 2.0_dp], v) >= -3.0_dp, &
   cumsum(v) >= -2.0_dp, diag(w) == p, upper_tri(w) == [0.1_dp, 0.2_dp, 0.3_dp], &
   index(w, 2, 1) == index(w, 1, 2), index(w, 3, 1) == 0.0_dp, index(w, 3, 2) == 0.0_dp, &
   diag(v) <= 0.5_dp]
prob = problem(minimize(sum(u) - sum(v) + sum(cumsum(u, dim=1)) + (p .mm. v)), cons)
call run('misc', prob, [u, v, w], cons)
end subroutine test_misc

subroutine test_param()
type(expr) :: x, p, n
type(constraint), allocatable :: cons(:)
type(problem) :: prob
p = parameter(3)
call p%set_value([1.0_dp, -2.0_dp, 0.5_dp])
x = variable(3)
cons = [x >= -1.0_dp]
prob = problem(minimize(sum_squares(x - p) + 2.0_dp*index(x, 1)), cons)
call run('param', prob, [x], cons)
n = variable(2, 2, nsd=.true.)
cons = [trace(n) >= -1.0_dp]
prob = problem(maximize(index(n, 1, 2)), cons)
call run('nsd', prob, [n], cons)
end subroutine test_param

end program test_core
