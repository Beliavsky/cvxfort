!> Disciplined geometric programming: the log-log curvature analysis (is_log_log_convex,
!> is_log_log_concave, ... and the DGP composition rule) and the reduction of a DGP problem to
!> a DCP problem in the logarithms of the variables.  Translated from cvxpy
!> expressions/expression.py (is_log_log_*, is_dgp), atoms/atom.py (the DGP composition
!> rule), the is_atom_log_log_* methods of the atoms, constraints/{zero,nonpos}.py (is_dgp)
!> and reductions/dgp2dcp/{dgp2dcp.py,util.py,canonicalizers/*.py}.
!>
!> The log-log curvature of the atoms is a table in this module (atom_ll below), by node kind
!> for the core affine kinds and by atom name for the registered atoms.
!>
!> Dgp2Dcp replaces each positive variable x by an unconstrained variable u = log(x) (with
!> log-transformed bounds), each positive parameter p by a parameter log(p), each positive
!> constant c by log(c), and each atom by its log-log canonicalization (products become sums,
!> sums log_sum_exp, ...).  A problem is solved with problem%solve(gp=.true.) (cvf_problem),
!> which solves the DCP problem and sets x = exp(u).
!>
!> Deviations: a constant subtree without parameters is replaced by the log of its value
!> (cvxpy canonicalizes it atom by atom, with the same result for DGP expressions);
!> elementwise log_sum_exp terms are stacked into one log_sum_exp along a dimension (the same
!> problem, other stuffed data); geo_mean uses the weights stored in the node (cvxpy's
!> fractions, exact for rational weights).
module cvf_dgp
use cvf_kinds, only: dp, nan, raise_error, cvf_value_error, cvf_type_error, &
   cvf_not_implemented, pos_inf, neg_inf
use cvf_expression
use cvf_atoms_affine
use cvf_constraint
use cvf_atoms_exp, only: exp, log, log_sum_exp
use cvf_atoms_pwl, only: max_atom => max
implicit none
private

public :: is_log_log_constant, is_log_log_convex, is_log_log_concave, is_log_log_affine, &
   log_log_curvature, is_dgp, con_is_dgp, is_log_log_constant_id, is_log_log_convex_id, &
   is_log_log_concave_id, is_log_log_affine_id, is_pos_id, dgp2dcp, dgp_error

character(len=*), parameter :: dgp_error = 'Problem does not follow DGP rules.'

! memo of the analysis for the current top-level query: -1 unknown, 0 false, 1 true
integer, allocatable, save :: m_cvx(:), m_ccv(:)
integer, save :: depth = 0

interface is_dgp
   module procedure is_dgp_e
end interface is_dgp

contains

! ================================ log-log curvature ======================================

!> start (or join) a top-level query: the memo is valid while depth > 0
recursive subroutine enter()
depth = depth + 1
if (depth > 1) return
if (allocated(m_cvx)) deallocate (m_cvx, m_ccv)
allocate (m_cvx(npool), m_ccv(npool))
m_cvx = -1
m_ccv = -1
end subroutine enter

recursive subroutine leave()
depth = depth - 1
end subroutine leave

!> cvxpy's is_pos: positive leaves (pos attribute, or a constant with positive entries)
recursive logical function is_pos_id(id) result(res)
integer, intent(in) :: id
select case (pool(id)%kind)
case (k_variable, k_parameter)
   res = pool(id)%pos
case (k_constant)
   res = all(constant_data(id) > 0.0_dp)
case default
   res = .false.
end select
end function is_pos_id

!> constant with positive entries (cvxpy's is_log_log_constant); in a DPP scope parameters
!> are not constant
recursive logical function is_log_log_constant_id(id) result(res)
integer, intent(in) :: id
real(kind=dp), allocatable :: v(:, :)
res = .false.
if (.not. is_constant_id(id)) return
select case (pool(id)%kind)
case (k_constant, k_parameter)
   res = is_pos_id(id)
case default
   v = evaluate(id)
   res = all(v > 0.0_dp)
end select
end function is_log_log_constant_id

recursive logical function is_log_log_convex_id(id) result(res)
integer, intent(in) :: id
call enter()
res = llcvx(id)
call leave()
end function is_log_log_convex_id

recursive logical function is_log_log_concave_id(id) result(res)
integer, intent(in) :: id
call enter()
res = llccv(id)
call leave()
end function is_log_log_concave_id

recursive logical function is_log_log_affine_id(id) result(res)
integer, intent(in) :: id
call enter()
res = llaff(id)
call leave()
end function is_log_log_affine_id

recursive logical function llaff(id) result(res)
integer, intent(in) :: id
res = is_log_log_constant_id(id)
if (.not. res) res = llcvx(id) .and. llccv(id)
end function llaff

!> the DGP composition rule (cvxpy's Atom.is_log_log_convex)
recursive logical function llcvx(id) result(res)
integer, intent(in) :: id
integer :: i, a
logical :: acvx, accv
if (id <= size(m_cvx)) then
   if (m_cvx(id) >= 0) then
      res = m_cvx(id) == 1
      return
   end if
end if
select case (pool(id)%kind)
case (k_variable, k_parameter, k_constant)
   res = is_log_log_constant_id(id) .or. is_pos_id(id)
case default
   if (is_log_log_constant_id(id)) then
      res = .true.
   else
      call atom_ll(id, acvx, accv)
      res = acvx
      if (res) then
         do i = 1, size(pool(id)%args)
            a = pool(id)%args(i)
            if (llaff(a)) cycle
            if (llcvx(a) .and. is_incr_id(id, i)) cycle
            if (llccv(a) .and. is_decr_id(id, i)) cycle
            res = .false.
            exit
         end do
      end if
   end if
end select
if (id <= size(m_cvx)) m_cvx(id) = merge(1, 0, res)
end function llcvx

recursive logical function llccv(id) result(res)
integer, intent(in) :: id
integer :: i, a
logical :: acvx, accv
if (id <= size(m_ccv)) then
   if (m_ccv(id) >= 0) then
      res = m_ccv(id) == 1
      return
   end if
end if
select case (pool(id)%kind)
case (k_variable, k_parameter, k_constant)
   res = is_log_log_constant_id(id) .or. is_pos_id(id)
case default
   if (is_log_log_constant_id(id)) then
      res = .true.
   else
      call atom_ll(id, acvx, accv)
      res = accv
      if (res) then
         do i = 1, size(pool(id)%args)
            a = pool(id)%args(i)
            if (llaff(a)) cycle
            if (llccv(a) .and. is_incr_id(id, i)) cycle
            if (llcvx(a) .and. is_decr_id(id, i)) cycle
            res = .false.
            exit
         end do
      end if
   end if
end select
if (id <= size(m_ccv)) m_ccv(id) = merge(1, 0, res)
end function llccv

!> is_atom_log_log_convex and is_atom_log_log_concave of a node
recursive subroutine atom_ll(id, cvx, ccv)
integer, intent(in) :: id
logical, intent(out) :: cvx, ccv
integer :: k
character(len=:), allocatable :: name
k = pool(id)%kind
cvx = .false.
ccv = .false.
select case (k)
case (k_add, k_sum, k_trace)
   cvx = .true.
case (k_multiply, k_div, k_index, k_transpose, k_reshape, k_hstack, k_vstack, &
   k_diag_vec, k_diag_mat, k_upper_tri, k_promote)
   cvx = .true.
   ccv = .true.
case (k_matmul)
   cvx = .true.
case (k_first_atom:)
   name = trim(atom_table(k - k_first_atom + 1)%name)
   select case (name)
   case ('exp', 'xexp', 'maximum', 'max', 'norm1', 'norm_inf', 'quad_form', &
      'quad_over_lin', 'pf_eigenvalue', 'eye_minus_inv')
      cvx = .true.
   case ('log', 'minimum', 'min', 'one_minus_pos')
      ccv = .true.
   case ('power', 'geo_mean', 'prod', 'cumprod', 'gmatmul')
      cvx = .true.
      ccv = .true.
   case ('pnorm')
      cvx = pool(id)%rpar(2) > 0.0_dp
      ccv = pool(id)%rpar(2) < 0.0_dp
   end select
end select
end subroutine atom_ll

!> log-log curvature as cvxpy's log_log_curvature: 'LOG-LOG CONSTANT', 'LOG-LOG AFFINE',
!> 'LOG-LOG CONVEX', 'LOG-LOG CONCAVE' or 'UNKNOWN'
recursive function log_log_curvature(e) result(s)
type(expr), intent(in) :: e
character(len=:), allocatable :: s
call enter()
if (is_log_log_constant_id(e%id)) then
   s = 'LOG-LOG CONSTANT'
else if (llaff(e%id)) then
   s = 'LOG-LOG AFFINE'
else if (llcvx(e%id)) then
   s = 'LOG-LOG CONVEX'
else if (llccv(e%id)) then
   s = 'LOG-LOG CONCAVE'
else
   s = 'UNKNOWN'
end if
call leave()
end function log_log_curvature

recursive logical function is_log_log_constant(e)
type(expr), intent(in) :: e
is_log_log_constant = is_log_log_constant_id(e%id)
end function is_log_log_constant

recursive logical function is_log_log_convex(e)
type(expr), intent(in) :: e
is_log_log_convex = is_log_log_convex_id(e%id)
end function is_log_log_convex

recursive logical function is_log_log_concave(e)
type(expr), intent(in) :: e
is_log_log_concave = is_log_log_concave_id(e%id)
end function is_log_log_concave

recursive logical function is_log_log_affine(e)
type(expr), intent(in) :: e
is_log_log_affine = is_log_log_affine_id(e%id)
end function is_log_log_affine

!> cvxpy's Expression.is_dgp(dpp): log-log convex or log-log concave (with dpp = .true. in a
!> DPP scope, where parameters are not constants)
recursive logical function is_dgp_e(e, dpp) result(res)
type(expr), intent(in) :: e
logical, intent(in), optional :: dpp
logical :: prev, d
d = .false.
if (present(dpp)) d = dpp
prev = dpp_scope_active()
if (d) call set_dpp_scope(.true.)
call enter()
res = llcvx(e%id) .or. llccv(e%id)
call leave()
call set_dpp_scope(prev)
end function is_dgp_e

!> cvxpy's Constraint.is_dgp: Equality of log-log affine expressions, Inequality lhs <= rhs
!> with lhs log-log convex and rhs log-log concave; other constraints are not DGP
recursive logical function con_is_dgp(c, dpp) result(res)
type(constraint), intent(in) :: c
logical, intent(in), optional :: dpp
logical :: prev, d
integer, allocatable :: a(:)
d = .false.
if (present(dpp)) d = dpp
prev = dpp_scope_active()
if (d) call set_dpp_scope(.true.)
a = cpool(c%id)%args
call enter()
select case (cpool(c%id)%kind)
case (c_equality)
   res = llaff(a(1)) .and. llaff(a(2))
case (c_inequality)
   res = llcvx(a(1)) .and. llccv(a(2))
case default
   res = .false.
end select
call leave()
call set_dpp_scope(prev)
end function con_is_dgp

! ================================ Dgp2Dcp ================================================

!> reduce the DGP problem (objective obj, sense 1 minimize or -1 maximize, constraints cons)
!> to a DCP problem in log space: new_obj (same sense) and new_cons (the canonicalized user
!> constraints, in order, then the auxiliary constraints).  vmap(1, k) is an original
!> variable and vmap(2, k) its log variable; pmap likewise for parameters (the log
!> parameters' values are set by the caller).  The problem must be DGP.
recursive subroutine dgp2dcp(obj, cons, new_obj, new_cons, vmap, pmap, stat, errmsg)
type(expr), intent(in) :: obj
type(constraint), intent(in) :: cons(:)
type(expr), intent(out) :: new_obj
type(constraint), allocatable, intent(out) :: new_cons(:)
integer, allocatable, intent(out) :: vmap(:, :), pmap(:, :)
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
integer, allocatable :: cmap(:), vm(:, :), pm(:, :), aux(:), ca(:)
integer :: nv, np, naux, i, st, n0
type(expr) :: l, r
character(len=:), allocatable :: msg
if (present(stat)) stat = 0
n0 = npool
allocate (cmap(n0), vm(2, 8), pm(2, 8), aux(8))
cmap = 0
nv = 0
np = 0
naux = 0
st = 0
call canon(obj%id, new_obj)
if (st /= 0) then
   call raise_error(st, msg, stat, errmsg)
   return
end if
allocate (new_cons(size(cons)))
do i = 1, size(cons)
   ! copies: canonicalization may create constraints and reallocate cpool
   ca = cpool(cons(i)%id)%args
   select case (cpool(cons(i)%id)%kind)
   case (c_equality)
      call canon(ca(1), l)
      call canon(ca(2), r)
      if (st == 0) new_cons(i) = equality(l, r)
   case (c_inequality)
      call canon(ca(1), l)
      call canon(ca(2), r)
      if (st == 0) new_cons(i) = inequality(l, r)
   case default
      st = cvf_type_error
      msg = dgp_error//' Only ==, <= and >= constraints are DGP.'
   end select
   if (st /= 0) then
      call raise_error(st, msg, stat, errmsg)
      return
   end if
end do
if (naux > 0) new_cons = [new_cons, (constraint(aux(i)), i=1, naux)]
vmap = vm(:, 1:nv)
pmap = pm(:, 1:np)

contains

   !> canonicalize the subtree of node id (memoized for the nodes of the original problem)
   recursive subroutine canon(id, out)
   integer, intent(in) :: id
   type(expr), intent(out) :: out
   type(expr), allocatable :: args(:)
   integer :: i, k, na
   integer, allocatable :: aid(:)
   out%id = 0
   if (st /= 0) return
   if (id <= n0) then
      if (cmap(id) > 0) then
         out%id = cmap(id)
         return
      end if
   end if
   k = pool(id)%kind
   select case (k)
   case (k_variable)
      call variable_canon(id, out)
   case (k_parameter)
      call parameter_canon(id, out)
   case (k_constant)
      out = constant(log(constant_data(id)))
   case default
      if (is_constant_id(id) .and. .not. has_param_id(id)) then
         out = constant(log(evaluate(id)))
      else
         na = size(pool(id)%args)
         aid = pool(id)%args
         allocate (args(na))
         do i = 1, na
            call canon(aid(i), args(i))
         end do
         if (st /= 0) return
         call atom_canon(id, args, out)
      end if
   end select
   if (st /= 0) return
   if (id <= n0) cmap(id) = out%id
   end subroutine canon

   !> a positive variable becomes an unconstrained variable (its log), with log bounds
   recursive subroutine variable_canon(id, out)
   integer, intent(in) :: id
   type(expr), intent(out) :: out
   real(kind=dp), allocatable :: lb(:), ub(:)
   integer :: m, n
   logical :: sym
   if (pool(id)%psd .or. pool(id)%nsd) then
      st = cvf_value_error
      msg = 'DGP does not support the ''PSD'' attribute on variables.'
      return
   end if
   if (.not. pool(id)%pos) then
      st = cvf_type_error
      msg = dgp_error//' Variables must be positive (pos=.true.).'
      return
   end if
   m = pool(id)%rows
   n = pool(id)%cols
   sym = pool(id)%symmetric
   if (allocated(pool(id)%lb)) lb = log_bound(reshape(pool(id)%lb, [size(pool(id)%lb)]))
   if (allocated(pool(id)%ub)) ub = log_bound(reshape(pool(id)%ub, [size(pool(id)%ub)]))
   if (allocated(lb) .and. allocated(ub)) then
      out = variable(m, n, symmetric=sym, lb=lb, ub=ub)
   else if (allocated(lb)) then
      out = variable(m, n, symmetric=sym, lb=lb)
   else if (allocated(ub)) then
      out = variable(m, n, symmetric=sym, ub=ub)
   else
      out = variable(m, n, symmetric=sym)
   end if
   call push2(vm, nv, id, out%id)
   end subroutine variable_canon

   !> a positive parameter becomes a parameter holding its log (value set by the caller)
   recursive subroutine parameter_canon(id, out)
   integer, intent(in) :: id
   type(expr), intent(out) :: out
   character(len=:), allocatable :: nm
   nm = pool(id)%name
   out = parameter(pool(id)%rows, pool(id)%cols, name=nm)
   if (allocated(pool(id)%data)) call set_leaf_value_internal(out%id, log(pool(id)%data))
   call push2(pm, np, id, out%id)
   end subroutine parameter_canon

   !> the log-log canonicalization of an atom (reductions/dgp2dcp/canonicalizers)
   recursive subroutine atom_canon(id, args, out)
   integer, intent(in) :: id
   type(expr), intent(in) :: args(:)
   type(expr), intent(out) :: out
   integer :: k, m, n, d
   character(len=:), allocatable :: name
   k = pool(id)%kind
   m = pool(id)%rows
   n = pool(id)%cols
   select case (k)
   case (k_add)
      out = add_canon(args, m, n)
   case (k_multiply)
      out = args(1) + args(2)
   case (k_div)
      out = args(1) - args(2)
   case (k_matmul)
      out = mulexpr_canon(args(1), args(2))
   case (k_sum)
      out = lse_axis(args(1), pool(id)%ipar(1), m, n)
   case (k_trace)
      out = log_sum_exp(diag(args(1)))
   case (k_index, k_transpose, k_reshape, k_hstack, k_vstack, k_diag_vec, k_diag_mat, &
      k_upper_tri, k_promote)
      out%id = copy_with_args(id, args%id)
   case (k_first_atom:)
      name = trim(atom_table(k - k_first_atom + 1)%name)
      select case (name)
      case ('exp')
         out = exp(args(1))
      case ('log')
         out = log(args(1))
      case ('xexp')
         out = args(1) + exp(args(1))
      case ('maximum', 'minimum', 'max', 'min')
         out%id = copy_with_args(id, args%id)
      case ('power')
         out = pool(id)%rpar(2)*args(1)
      case ('geo_mean')
         out = geo_mean_canon(id, args(1))
      case ('norm1')
         out = lse_axis(args(1), pool(id)%ipar(1), m, n)
      case ('norm_inf')
         d = pool(id)%ipar(1)
         if (d == 0) then
            out = max_atom(args(1))
         else
            out = reshape(max_atom(args(1), dim=d), [m, n])
         end if
      case ('pnorm')
         out = (1.0_dp/pool(id)%rpar(2))* &
            lse_axis(pool(id)%rpar(2)*args(1), pool(id)%ipar(1), m, n)
      case ('quad_form')
         out = quad_form_canon(args(1), args(2))
      case ('quad_over_lin')
         out = log_sum_exp(2.0_dp*args(1)) - args(2)
      case ('prod')
         d = pool(id)%ipar(1)
         if (d == 0) then
            out = sum(args(1))
         else
            out = reshape(sum(args(1), dim=d), [m, n])
         end if
      case ('cumprod')
         out = cumsum(args(1), dim=pool(id)%ipar(1))
      case ('one_minus_pos')
         out = log(1.0_dp - exp(args(1)))
      case ('pf_eigenvalue')
         call pf_eigenvalue_canon(args(1), out)
      case ('eye_minus_inv')
         call eye_minus_inv_canon(args(1), out)
      case ('gmatmul')
         out = constant(reshape(pool(id)%rpar, pool(id)%ipar(1:2))) .mm. args(1)
      case default
         st = cvf_not_implemented
         msg = dgp_error//' No log-log canonicalization for atom '//name//'.'
      end select
   case default
      st = cvf_type_error
      msg = dgp_error//' The expression '//kind_name(k)//' is not log-log convex or concave.'
   end select
   end subroutine atom_canon

   !> rho(X) <= lambda iff X v <= lambda v for some v > 0 (in log space)
   recursive subroutine pf_eigenvalue_canon(x, out)
   type(expr), intent(in) :: x
   type(expr), intent(out) :: out
   type(expr) :: lam, v, lhs
   type(constraint) :: c
   lam = variable()
   v = variable(nrows(x))
   lhs = mulexpr_canon(x, v)
   c = lhs <= lam + v
   call push1(aux, naux, c%id)
   out = lam
   end subroutine pf_eigenvalue_canon

   !> (I - X)^-1 <= Y iff Y X + I <= Y, written diag(U + log(1 - exp(log(YX) - U))) >= 0
   !> with U = log Y
   recursive subroutine eye_minus_inv_canon(x, out)
   type(expr), intent(in) :: x
   type(expr), intent(out) :: out
   type(expr) :: u, yx, om
   type(constraint) :: c
   u = variable(nrows(x), ncols(x))
   yx = mulexpr_canon(u, x)
   om = log(1.0_dp - exp(yx - u))
   c = diag(u + om) >= 0.0_dp
   call push1(aux, naux, c%id)
   out = u
   end subroutine eye_minus_inv_canon

end subroutine dgp2dcp

!> log of a bound vector, -inf for nonpositive lower bounds
recursive function log_bound(b) result(lb)
real(kind=dp), intent(in) :: b(:)
real(kind=dp), allocatable :: lb(:)
integer :: i
allocate (lb(size(b)))
do i = 1, size(b)
   if (b(i) <= 0.0_dp) then
      lb(i) = neg_inf()
   else if (b(i) == pos_inf()) then
      lb(i) = pos_inf()
   else
      lb(i) = log(b(i))
   end if
end do
end function log_bound

recursive subroutine push1(list, n, v)
integer, allocatable, intent(inout) :: list(:)
integer, intent(inout) :: n
integer, intent(in) :: v
integer, allocatable :: tmp(:)
if (n == size(list)) then
   allocate (tmp(2*n))
   tmp(1:n) = list(1:n)
   call move_alloc(tmp, list)
end if
n = n + 1
list(n) = v
end subroutine push1

recursive subroutine push2(list, n, a, b)
integer, allocatable, intent(inout) :: list(:, :)
integer, intent(inout) :: n
integer, intent(in) :: a, b
integer, allocatable :: tmp(:, :)
if (n == size(list, 2)) then
   allocate (tmp(2, 2*n))
   tmp(:, 1:n) = list(:, 1:n)
   call move_alloc(tmp, list)
end if
n = n + 1
list(:, n) = [a, b]
end subroutine push2

!> cvxpy's add_canon: elementwise log_sum_exp of the summands (scalars broadcast)
recursive type(expr) function add_canon(args, m, n) result(out)
type(expr), intent(in) :: args(:)
integer, intent(in) :: m, n
type(expr), allocatable :: cols(:)
integer :: i
allocate (cols(size(args)))
do i = 1, size(args)
   if (nsize(args(i)) == 1 .and. m*n /= 1) then
      cols(i) = promote(args(i), m*n, 1)
   else
      cols(i) = vec(args(i))
   end if
end do
if (m*n == 1) then
   out = log_sum_exp(hstack(cols))
else
   out = reshape(log_sum_exp(hstack(cols), dim=2), [m, n])
end if
end function add_canon

!> cvxpy's sum_canon (and norm1_canon): log_sum_exp of all entries (dim 0) or along dim,
!> shaped (m x n)
recursive type(expr) function lse_axis(x, dim, m, n) result(out)
type(expr), intent(in) :: x
integer, intent(in) :: dim, m, n
if (dim == 0) then
   out = log_sum_exp(x)
else
   out = reshape(log_sum_exp(x, dim=dim), [m, n])
end if
end function lse_axis

!> cvxpy's mulexpression_canon: entry (i, j) of log(exp(L) exp(R)) is
!> log_sum_exp_k(L(i, k) + R(k, j))
recursive type(expr) function mulexpr_canon(l, r) result(out)
type(expr), intent(in) :: l, r
type(expr), allocatable :: cols(:)
integer :: m, p, n, i, j
m = nrows(l)
p = ncols(l)
n = ncols(r)
allocate (cols(m*n))
do j = 1, n
   do i = 1, m
      cols(i + (j - 1)*m) = transpose(slice(l, i, i, 1, p)) + slice(r, 1, p, j, j)
   end do
end do
if (p == 1) then
   out = reshape(hstack(cols), [m, n])
else
   out = reshape(log_sum_exp(hstack(cols), dim=1), [m, n])
end if
end function mulexpr_canon

!> cvxpy's quad_form_canon: log_sum_exp of log(P(i, j)) + x(i) + x(j)
recursive type(expr) function quad_form_canon(x, p) result(out)
type(expr), intent(in) :: x, p
real(kind=dp), allocatable :: ones(:, :)
integer :: n
n = nrows(x)
allocate (ones(1, n))
ones = 1.0_dp
out = log_sum_exp(p + (x .mm. ones) + (transpose(ones) .mm. transpose(x)))
end function quad_form_canon

!> cvxpy's geo_mean_canon: sum_i p_i x_i / sum(p) along the reduced dimension, with the
!> weights of the node (ipar = [dim, keepdims, nw, num(nw), den(nw), nred, kept mask(nred)])
recursive type(expr) function geo_mean_canon(id, x) result(out)
integer, intent(in) :: id
type(expr), intent(in) :: x
integer, allocatable :: ip(:)
real(kind=dp), allocatable :: w(:), wfull(:)
integer :: nw, nred, d, i, k
ip = pool(id)%ipar
d = ip(1)
nw = ip(3)
w = [(real(ip(3 + i), dp)/real(ip(3 + nw + i), dp), i=1, nw)]
w = w/sum(w)
nred = ip(4 + 2*nw)
allocate (wfull(nred))
wfull = 0.0_dp
k = 0
do i = 1, nred
   if (ip(4 + 2*nw + i) == 1) then
      k = k + 1
      wfull(i) = w(k)
   end if
end do
select case (d)
case (0)
   out = constant(reshape(wfull, [1, nred])) .mm. vec(x)
case (1)
   out = transpose(x) .mm. constant(wfull)
case default
   out = x .mm. constant(wfull)
end select
out = reshape(out, [pool(id)%rows, pool(id)%cols])
end function geo_mean_canon

end module cvf_dgp
