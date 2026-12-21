!> A diet linear program: choose nonnegative amounts of foods to meet nutrient requirements at
!> minimum cost, then print the solution, the duals (shadow prices of the nutrients) and the
!> problem data passed to Clarabel.
program xlp
use cvf_kinds, only: dp
use cvf_expression, only: expr, variable
use cvf_atoms_affine
use cvf_constraint, only: constraint, operator(>=), operator(<=)
use cvf_problem, only: problem, minimize, problem_data
use cvf_sparse, only: csc_to_dense
implicit none
character(len=*), parameter :: foods(4) = ['bread ', 'milk  ', 'cheese', 'potato']
character(len=*), parameter :: nutrients(3) = ['calories', 'protein ', 'fat     ']
real(kind=dp), parameter :: cost(4) = [2.0_dp, 3.5_dp, 8.0_dp, 1.5_dp]
! nutrient content (rows) per unit of food (columns)
real(kind=dp), parameter :: content(3, 4) = reshape([ &
   65.0_dp, 8.0_dp, 1.0_dp, &
   150.0_dp, 8.0_dp, 8.0_dp, &
   110.0_dp, 7.0_dp, 9.0_dp, &
   160.0_dp, 4.0_dp, 0.5_dp], [3, 4])
real(kind=dp), parameter :: required(3) = [2000.0_dp, 55.0_dp, 20.0_dp]
type(expr) :: x
type(constraint) :: cons(2)
type(problem) :: prob
type(problem_data) :: data
real(kind=dp), allocatable :: xv(:), duals(:)
integer :: i

x = variable(4, name='amount', nonneg=.true.)
cons(1) = matmul(content, x) >= required
cons(2) = x <= 10.0_dp
prob = problem(minimize(matmul(cost, x)), cons)
call prob%solve()
write (*, '(a,a)') 'status: ', prob%status
write (*, '(a,f12.6)') 'minimum cost: ', prob%value
xv = x%value_vec()
do i = 1, size(foods)
   write (*, '(2x,a8,f12.6)') foods(i), xv(i)
end do
duals = cons(1)%dual_vec()
write (*, '(a)') 'shadow prices of the requirements:'
do i = 1, size(nutrients)
   write (*, '(2x,a8,f12.6)') nutrients(i), duals(i)
end do
call prob%get_problem_data(data)
write (*, '(a,i0,a,i0,a,i0,a,i0)') 'Clarabel data: n = ', size(data%q), ', m = ', &
   size(data%b), ', zero cone ', data%dims_zero, ', nonnegative cone ', data%dims_nonneg
end program xlp
