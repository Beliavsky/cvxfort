!> Regression tests of the Clarabel translation on near-infeasible problems against Python
!> clarabel (tools/ref_clarabel_infeas.py): the feasibility problems of cvxpy's DQCP bisection
!> just outside the feasible set (exponential, second-order and PSD cones), where the iterates
!> head to infinity.  The statuses and iteration counts must be those of Clarabel.rs, except
!> on the long runs (more than 30 iterations) of problems with PSD cones: the dense products of
!> the PSD scalings use BLAS in Clarabel.rs, whose rounding is not reproduced, and the chaotic
!> trajectories of these runs diverge after some iterations.  For them the status must only
!> agree in kind (solved or not); the exact agreements are counted.
program test_clarabel_infeas
use cvf_kinds, only: dp
use cvf_sparse, only: csc_matrix, csc_from_triplets
use cvf_clarabel
use cvf_test_utils, only: load_reference, ref, check_true, finish_tests
implicit none
integer :: k, nprob, nlong = 0, nlong_exact = 0
character(len=16) :: name
call load_reference('test/reference_clarabel_infeas.txt')
nprob = nint(sum(ref('nprob')))
write (*, '(a)') 'problem  status (python)                                   iter (python)'
do k = 1, nprob
   write (name, '(a,i0)') 'p', k
   call run_problem(trim(name))
end do
write (*, '(a,i0,a,i0,a)') 'long PSD runs: ', nlong_exact, ' of ', nlong, &
   ' with the status and iteration count of Clarabel.rs'
call finish_tests('test_clarabel_infeas')

contains

subroutine run_problem(name)
character(len=*), intent(in) :: name
type(csc_matrix) :: p, a
real(kind=dp), allocatable :: q(:), b(:), dims(:), cf(:)
type(cone_spec), allocatable :: cones(:)
type(clarabel_solution) :: sol
type(clarabel_settings) :: settings
integer :: n, m, i, status_ref, iter_ref
dims = ref(name//'_dims')
n = nint(dims(1))
m = nint(dims(2))
p = sparse_ref(name//'_P', n, n)
a = sparse_ref(name//'_A', m, n)
q = ref(name//'_q')
b = ref(name//'_b')
cf = ref(name//'_cones')
allocate (cones(size(cf)/3))
do i = 1, size(cones)
   cones(i)%kind = nint(cf(3*i - 2))
   cones(i)%dim = nint(cf(3*i - 1))
   cones(i)%alpha = cf(3*i)
end do
settings%verbose = .false.
call clarabel_solve(p, q, a, b, cones, sol, settings)
status_ref = nint(sum(ref(name//'_status')))
iter_ref = nint(sum(ref(name//'_iter')))
write (*, '(a6,1x,a24,1x,a24,2i5)') name, status_name(sol%status), status_name(status_ref), &
   sol%iterations, iter_ref
if (any(cones%kind == cone_psd_triangle) .and. iter_ref > 30) then
   nlong = nlong + 1
   if (sol%status == status_ref .and. sol%iterations == iter_ref) nlong_exact = nlong_exact + 1
   call check_true(name//' solved or not '//status_name(sol%status), &
      is_solved(sol%status) .eqv. is_solved(status_ref))
else
   call check_true(name//' status '//status_name(sol%status), sol%status == status_ref)
   call check_true(name//' iterations', sol%iterations == iter_ref)
end if
end subroutine run_problem

logical function is_solved(status)
integer, intent(in) :: status
is_solved = status == status_solved .or. status == status_almost_solved
end function is_solved

function sparse_ref(name, m, n) result(s)
character(len=*), intent(in) :: name
integer, intent(in) :: m, n
type(csc_matrix) :: s
s = csc_from_triplets(m, n, nint(ref(name//'_rows')), nint(ref(name//'_cols')), &
   ref(name//'_vals'))
end function sparse_ref

end program test_clarabel_infeas
