!> The reduction chain from a DCP problem to the conic data of Clarabel, and the inversion of
!> the solution.  Translated from cvxpy reductions/flip_objective.py, dcp2cone/dcp2cone.py,
!> canonicalization.py, subexpr_cache.py, cvx_attr2constr.py, cone2cone/exact.py (PSD ->
!> SvecPSD, NonPos -> NonNeg), dcp2cone/cone_matrix_stuffing.py, matrix_stuffing.py,
!> inverse_data.py,
!> solvers/conic_solvers/conic_solver.py (format_constraints, apply) and clarabel_conif.py.
!>
!> The steps reproduce cvxpy's chain for solver=CLARABEL, so that the variable order, the
!> constraint order and the stuffed data (P, q, A, b, cones) equal cvxpy's get_problem_data:
!>   FlipObjective (maximize) -> Dcp2Cone (quad_obj when the objective has a quadratic term)
!>   -> CvxAttr2Constr (attribute and bound constraints placed first) -> ExactCone2Cone
!>   (PSD -> scaled upper triangle) -> ConeMatrixStuffing (grouped Zero, NonNeg, SOC, PSD,
!>   ExpCone, PowCone3D) -> ConicSolver.format_constraints (Clarabel's A x + s = b, s in K).
!> CvxAttr2Constr needs no copy of the expression trees: a variable with a symmetric attribute
!> is mapped by the coefficient backend to its upper triangle, and the other attributes only
!> add constraints.
!>
!> Dcp2Cone canonicalizes structurally identical subtrees once (cvxpy's subexpression cache,
!> see expr_key and canon_tree): log(x) written twice, or min(y) in the objective and inside
!> ptp(y) in a constraint, share one auxiliary variable and its constraints.
!>
!> Canonicalizers of nonlinear atoms are registered with register_canon (see
!> doc/adding_atoms.md): canon(id, args, out, cons) receives the node and its canonicalized
!> arguments and returns an affine (or SymbolicQuadForm) expression and new constraints.
!>
!> Parameters (cvxpy's DPP path: ParamConeProg of dcp2cone/cone_matrix_stuffing.py and
!> apply_parameters): with dpp = .true. the problem is canonicalized once with the parameters
!> kept symbolic (constant subtrees containing parameters are canonicalized too, as cvxpy's
!> canonicalize_params), and the data P, q, offset, A, b are stored as affine functions of the
!> stacked parameter vector theta (param_tensor: value(idx) += v * theta(slice), slice 0 the
!> constant part).  apply_parameters re-evaluates the data for the current parameter values
!> without canonicalizing again.  Without dpp the parameters are evaluated (cvxpy's
!> EvalParams) and the tensors have only slice 0.
module cvf_canon
use, intrinsic :: iso_fortran_env, only: int64
use cvf_kinds, only: dp, nan, raise_error, cvf_value_error, cvf_type_error, &
   cvf_not_implemented, pos_inf, neg_inf
use cvf_sparse, only: csc_matrix, csc_from_triplets, csc_to_dense, csc_nnz
use cvf_expression
use cvf_atoms_affine
use cvf_constraint
use cvf_linop
use cvf_clarabel, only: cone_spec, zero_cone, nonneg_cone, soc_cone, cl_exp_cone => exp_cone, &
   pow_cone, psd_triangle_cone
implicit none
private

public :: canon_fn, register_canon, problem_data, build_problem_data, recover_values, &
   recover_duals, clear_values, apply_parameters, num_canonicalizations, param_tensor

abstract interface
   !> canonicalize node id with canonicalized arguments args: out (affine, or with
   !> SymbolicQuadForm terms for the quadratic path) and the new constraints cons
   recursive subroutine canon_fn(id, args, out, cons)
      import :: expr, constraint
      integer, intent(in) :: id
      type(expr), intent(in) :: args(:)
      type(expr), intent(out) :: out
      type(constraint), allocatable, intent(out) :: cons(:)
   end subroutine canon_fn
end interface

type :: canon_entry
   procedure(canon_fn), pointer, nopass :: cone => null() !< Dcp2Cone canonicalizer
   procedure(canon_fn), pointer, nopass :: quad => null() !< quadratic-objective canonicalizer
   logical :: affine = .false.  !< an affine atom (not in cvxpy's CANON_METHODS)
end type canon_entry

!> a structural signature (cvxpy's subexpr_cache Signature) as integer words
type :: sig_t
   integer(int64), allocatable :: s(:)
end type sig_t

!> per-apply state of the subexpression cache of Dcp2Cone (cvxpy's StructuralKeyCache,
!> cse_cache and affine_above_relevant_cache)
type :: cse_state
   logical :: quad_obj = .false.          !< quadratic objective (Dcp2Cone's quad_obj)
   logical :: dpp = .false.               !< parameters kept symbolic
   integer, allocatable :: ekey(:)        !< structural key of each node (0: not built)
   integer, allocatable :: rel(:)         !< affine_above relevance (-1 unknown, 0, 1)
   integer :: nkeys = 0                   !< number of interned signatures
   type(sig_t), allocatable :: sigs(:)    !< signature of each key
   integer(int64), allocatable :: hsh(:)  !< hash of each signature
   integer, allocatable :: next(:)        !< hash chains
   integer, allocatable :: head(:)        !< hash buckets (a power of two)
   integer, allocatable :: out(:, :)      !< canonical node of (key, slot), 0 if none;
                                          !< slot 0/1: affine_above, 2: independent of it
end type cse_state

type(canon_entry), allocatable, save :: canon_table(:)
logical, save :: canon_params = .false.   !< canonicalize constant subtrees with parameters
integer, save :: ncanon = 0               !< number of canonicalizations (build_problem_data)

!> an affine function of theta: out(idx(k)) += v(k) * theta(sl(k)), theta(0) = 1
type :: param_tensor
   integer, allocatable :: idx(:), sl(:)
   real(kind=dp), allocatable :: v(:)
end type param_tensor

!> the stuffed conic problem (cvxpy's get_problem_data(solver=CLARABEL) data) and the data
!> needed to recover the solution
type, public :: problem_data
   type(csc_matrix) :: p                     !< quadratic objective (full symmetric), n x n
   real(kind=dp), allocatable :: q(:)        !< linear objective
   real(kind=dp) :: offset = 0.0_dp          !< constant of the objective
   type(csc_matrix) :: a                     !< A x + s = b, s in the cones
   real(kind=dp), allocatable :: b(:)
   logical :: quad_obj = .false.             !< P present (cvxpy's data has a 'P' key)
   type(cone_spec), allocatable :: cones(:)  !< Clarabel cones in order
   integer :: dims_zero = 0, dims_nonneg = 0, dims_exp = 0
   integer, allocatable :: dims_soc(:), dims_psd(:)
   real(kind=dp), allocatable :: dims_p3d(:)
   ! inverse data
   integer, allocatable :: var_ids(:)        !< variable nodes in the order of x
   integer, allocatable :: var_off(:)        !< their 0-based offsets in x
   integer, allocatable :: final_cons(:)     !< constraints in the order of the rows of A
   integer, allocatable :: final_row(:)      !< their first row (0-based)
   integer, allocatable :: user_cons(:)      !< the problem's constraints
   integer, allocatable :: user_final(:)     !< index in final_cons of each of them
   ! parametrized data (DPP): the data as affine functions of the parameter values
   logical :: parametrized = .false.         !< parameters kept symbolic (DPP)
   integer, allocatable :: param_ids(:)      !< parameter nodes, in the order of theta
   integer :: nparam = 0                     !< length of theta
   type(param_tensor) :: ta, tb, tq, tp, td  !< A%nzval, b, q, P%nzval, offset
end type problem_data

contains

!> register the canonicalizers of atom kind (cone: always; quad: when the atom is in the
!> affine head of a quadratic objective).  affine: the atom is affine for Dcp2Cone (cvxpy
!> canonicalizes it by copying it with its canonicalized arguments, which inherit
!> affine_above); cone then gives that copy.
recursive subroutine register_canon(kind, cone, quad, affine)
integer, intent(in) :: kind
procedure(canon_fn), optional :: cone, quad
logical, intent(in), optional :: affine
type(canon_entry), allocatable :: tmp(:)
integer :: i
i = kind - k_first_atom + 1
if (i < 1) call raise_error(cvf_value_error, 'register_canon: not an atom kind')
if (.not. allocated(canon_table)) allocate (canon_table(max(16, i)))
if (size(canon_table) < i) then
   allocate (tmp(max(2*size(canon_table), i)))
   tmp(1:size(canon_table)) = canon_table
   call move_alloc(tmp, canon_table)
end if
if (present(cone)) canon_table(i)%cone => cone
if (present(quad)) canon_table(i)%quad => quad
if (present(affine)) canon_table(i)%affine = affine
end subroutine register_canon

recursive subroutine push(list, n, v)
integer, allocatable, intent(inout) :: list(:)
integer, intent(inout) :: n
integer, intent(in) :: v
integer, allocatable :: tmp(:)
if (.not. allocated(list)) allocate (list(16))
if (n == size(list)) then
   allocate (tmp(2*n))
   tmp(1:n) = list(1:n)
   call move_alloc(tmp, list)
end if
n = n + 1
list(n) = v
end subroutine push

! ================================ Dcp2Cone ===============================================

! ======================= structural subexpression cache (subexpr_cache.py) ================

!> start the per-apply cache state of build_problem_data
recursive subroutine cse_init(st, quad_obj, dpp)
type(cse_state), intent(out) :: st
logical, intent(in) :: quad_obj, dpp
integer :: nb
st%quad_obj = quad_obj
st%dpp = dpp
allocate (st%ekey(max(npool, 16)), st%rel(max(npool, 16)))
st%ekey = 0
st%rel = -1
nb = 1024
do while (nb < 2*npool)
   nb = 2*nb
end do
allocate (st%head(0:nb - 1), st%sigs(64), st%hsh(64), st%next(64), st%out(64, 0:2))
st%head = 0
st%out = 0
st%nkeys = 0
end subroutine cse_init

!> make room for node id in the per-node arrays
recursive subroutine cse_grow_nodes(st, id)
type(cse_state), intent(inout) :: st
integer, intent(in) :: id
integer, allocatable :: t1(:), t2(:)
integer :: n
n = size(st%ekey)
if (id <= n) return
allocate (t1(max(2*n, id)), t2(max(2*n, id)))
t1 = 0
t2 = -1
t1(1:n) = st%ekey
t2(1:n) = st%rel
call move_alloc(t1, st%ekey)
call move_alloc(t2, st%rel)
end subroutine cse_grow_nodes

!> hash of a signature (polynomial modulo the prime 2^31 - 1 of 31-bit folded words)
recursive integer(int64) function sig_hash(s) result(h)
integer(int64), intent(in) :: s(:)
integer(int64), parameter :: p = 2147483647_int64, mask = 2147483647_int64
integer(int64) :: v
integer :: i
h = 17_int64
do i = 1, size(s)
   v = iand(ieor(s(i), shiftr(s(i), 31)), mask)
   h = mod(h*1000003_int64 + v, p)
end do
end function sig_hash

!> the compact key of a signature (cvxpy's StructuralKeyCache.intern_signature)
recursive integer function intern_signature(st, s) result(key)
type(cse_state), intent(inout) :: st
integer(int64), intent(in) :: s(:)
integer(int64) :: h
integer :: b, n
type(sig_t), allocatable :: ts(:)
integer(int64), allocatable :: th(:)
integer, allocatable :: tn(:), to(:, :)
h = sig_hash(s)
b = int(iand(h, int(size(st%head) - 1, int64)))
key = st%head(b)
do while (key > 0)
   if (st%hsh(key) == h) then
      if (size(st%sigs(key)%s) == size(s)) then
         if (all(st%sigs(key)%s == s)) return
      end if
   end if
   key = st%next(key)
end do
n = size(st%sigs)
if (st%nkeys == n) then
   allocate (ts(2*n), th(2*n), tn(2*n), to(2*n, 0:2))
   ts(1:n) = st%sigs
   th(1:n) = st%hsh
   tn(1:n) = st%next
   to = 0
   to(1:n, :) = st%out
   call move_alloc(ts, st%sigs)
   call move_alloc(th, st%hsh)
   call move_alloc(tn, st%next)
   call move_alloc(to, st%out)
end if
st%nkeys = st%nkeys + 1
key = st%nkeys
st%sigs(key)%s = s
st%hsh(key) = h
st%next(key) = st%head(b)
st%head(b) = key
end function intern_signature

!> signature words of a dense array: shape and the bits of the values in column-major order
!> (cvxpy's ("const-val", shape, dtype, tobytes()))
recursive function dense_sig(tag, a) result(s)
integer, intent(in) :: tag
real(kind=dp), intent(in) :: a(:, :)
integer(int64), allocatable :: s(:)
s = [int(tag, int64), int(size(a, 1), int64), int(size(a, 2), int64), &
   transfer(reshape(a, [size(a)]), 0_int64, size(a))]
end function dense_sig

!> signature words of a sparse matrix: shape, pattern and the bits of the values
recursive function sparse_sig(tag, a) result(s)
integer, intent(in) :: tag
type(csc_matrix), intent(in) :: a
integer(int64), allocatable :: s(:)
integer :: nz
nz = csc_nnz(a)
s = [int(tag, int64), int(a%m, int64), int(a%n, int64), int(nz, int64)]
if (allocated(a%colptr)) s = [s, int(a%colptr, int64)]
if (nz > 0) s = [s, int(a%rowval(1:nz), int64), transfer(a%nzval(1:nz), 0_int64, nz)]
end function sparse_sig

!> structural key of the subtree of node id (cvxpy's expr_key): equal keys exactly when the
!> subtrees have the same node kinds, shapes, atom data and leaves.  Variables are keyed by
!> their id, parameters by their id when they stay symbolic (DPP) and otherwise by their
!> value (cvxpy's EvalParams turns them into constants first), dense constants by value
!> (cvxpy keys small constants by value and large ones by their source array; a Fortran array
!> is copied into the node, so equal values stand for the same source), sparse constants by
!> value up to 64 stored entries and otherwise by node id.  Atom nodes are keyed by kind,
!> shape, data (ipar, rpar, sdata) and the keys of their arguments.
recursive integer function expr_key(st, id) result(key)
type(cse_state), intent(inout) :: st
integer, intent(in) :: id
integer(int64), allocatable :: s(:)
integer, allocatable :: args(:), ck(:)
integer :: k, i
integer, parameter :: max_hash_size = 64
call cse_grow_nodes(st, id)
if (st%ekey(id) > 0) then
   key = st%ekey(id)
   return
end if
k = pool(id)%kind
select case (k)
case (k_variable)
   s = [1_int64, int(pool(id)%leaf_id, int64)]
case (k_parameter)
   if (st%dpp .or. .not. allocated(pool(id)%data)) then
      s = [2_int64, int(pool(id)%leaf_id, int64)]
   else
      s = dense_sig(3, pool(id)%data)
   end if
case (k_constant)
   if (pool(id)%sparse) then
      if (csc_nnz(pool(id)%sdata) <= max_hash_size) then
         s = sparse_sig(4, pool(id)%sdata)
      else
         s = [5_int64, int(id, int64)]
      end if
   else
      s = dense_sig(3, pool(id)%data)
   end if
case default
   args = pool(id)%args
   allocate (ck(size(args)))
   do i = 1, size(args)
      ck(i) = expr_key(st, args(i))
   end do
   s = [6_int64, int(k, int64), int(pool(id)%rows, int64), int(pool(id)%cols, int64)]
   if (allocated(pool(id)%ipar)) then
      s = [s, int(size(pool(id)%ipar), int64), int(pool(id)%ipar, int64)]
   else
      s = [s, -1_int64]
   end if
   if (allocated(pool(id)%rpar)) then
      s = [s, int(size(pool(id)%rpar), int64), &
         transfer(pool(id)%rpar, 0_int64, size(pool(id)%rpar))]
   else
      s = [s, -1_int64]
   end if
   if (allocated(pool(id)%sdata%colptr)) then
      s = [s, sparse_sig(7, pool(id)%sdata)]
   else
      s = [s, -1_int64]
   end if
   if (allocated(pool(id)%data)) then
      s = [s, dense_sig(8, pool(id)%data)]
   else
      s = [s, -1_int64]
   end if
   s = [s, int(size(ck), int64), int(ck, int64)]
end select
key = intern_signature(st, s)
st%ekey(id) = key
end function expr_key

!> canon_table entry of an atom kind (0 when none)
recursive integer function canon_index(k) result(i)
integer, intent(in) :: k
i = k - k_first_atom + 1
if (i < 1) then
   i = 0
else if (.not. allocated(canon_table)) then
   i = 0
else if (i > size(canon_table)) then
   i = 0
end if
end function canon_index

!> is kind k affine for Dcp2Cone (not in CANON_METHODS: its arguments inherit affine_above)
recursive logical function affine_kind(k) result(aff)
integer, intent(in) :: k
integer :: i
if (k < k_first_atom) then
   aff = k /= k_cumsum
else
   i = canon_index(k)
   aff = .false.
   if (i > 0) aff = canon_table(i)%affine
end if
end function affine_kind

!> whether the canonicalization of node id depends on affine_above (cvxpy's
!> Dcp2Cone._affine_above_relevant): a quadratic-objective canonicalizer could fire in the
!> node or below it through affine nodes only
recursive logical function affine_above_relevant(st, id) result(rel)
type(cse_state), intent(inout) :: st
integer, intent(in) :: id
integer, allocatable :: args(:)
integer :: k, i
rel = .false.
if (.not. st%quad_obj) return
call cse_grow_nodes(st, id)
if (st%rel(id) >= 0) then
   rel = st%rel(id) == 1
   return
end if
k = pool(id)%kind
i = canon_index(k)
if (i > 0) then
   if (associated(canon_table(i)%quad)) rel = .true.
end if
if (.not. rel .and. affine_kind(k)) then
   args = pool(id)%args
   do i = 1, size(args)
      if (affine_above_relevant(st, args(i))) then
         rel = .true.
         exit
      end if
   end do
end if
st%rel(id) = merge(1, 0, rel)
end function affine_above_relevant

!> the cache key of node id (cvxpy's Dcp2Cone._make_cache_key): its structural key and the
!> slot affine_above (0 or 1) when the result depends on it, else 2 (cvxpy's None)
recursive subroutine make_cache_key(st, id, affine_above, key, slot)
type(cse_state), intent(inout) :: st
integer, intent(in) :: id
logical, intent(in) :: affine_above
integer, intent(out) :: key, slot
key = expr_key(st, id)
if (affine_above_relevant(st, id)) then
   slot = merge(1, 0, affine_above)
else
   slot = 2
end if
end subroutine make_cache_key

! ================================ Dcp2Cone ===============================================

!> canonicalize the tree of node id; affine_above: the path to the root is affine.
!> Structurally identical subtrees are canonicalized once (cvxpy's CSE cache of
!> Dcp2Cone.canonicalize_tree): a later occurrence reuses the canonical expression of the
!> first one and adds no constraints.
recursive subroutine canon_tree(id, affine_above, st, out, cons, ncons)
integer, intent(in) :: id
logical, intent(in) :: affine_above
type(cse_state), intent(inout) :: st
integer, intent(out) :: out
integer, allocatable, intent(inout) :: cons(:)
integer, intent(inout) :: ncons
integer :: k, na, i, ai, slot, key
integer, allocatable :: args(:), newargs(:)
logical :: changed, aff
type(expr), allocatable :: ea(:)
type(expr) :: o
type(constraint), allocatable :: c(:)
k = pool(id)%kind
if (k <= k_constant) then
   out = id
   return
end if
if (is_constant_id(id)) then
   if (.not. canon_params) then
      out = id
      return
   else if (.not. has_param_id(id)) then
      out = id
      return
   end if
end if
call make_cache_key(st, id, affine_above, key, slot)
if (st%out(key, slot) > 0) then
   out = st%out(key, slot)
   return
end if
aff = affine_kind(k)
args = pool(id)%args
na = size(args)
allocate (newargs(na))
changed = .false.
do i = 1, na
   call canon_tree(args(i), aff .and. affine_above, st, ai, cons, ncons)
   newargs(i) = ai
   if (ai /= args(i)) changed = .true.
end do
if (k >= k_first_atom) then
   allocate (ea(na))
   ea%id = newargs
   i = canon_index(k)
   if (i == 0) call no_canon(k)
   if (st%quad_obj .and. affine_above .and. associated(canon_table(i)%quad)) then
      call canon_table(i)%quad(id, ea, o, c)
   else if (associated(canon_table(i)%cone)) then
      call canon_table(i)%cone(id, ea, o, c)
   else
      call no_canon(k)
   end if
   out = o%id
   if (allocated(c)) then
      do i = 1, size(c)
         call push(cons, ncons, c(i)%id)
      end do
   end if
else if (k == k_cumsum) then
   call cumsum_canon(id, newargs(1), out, cons, ncons)
else if (changed) then
   out = copy_with_args(id, newargs)
else
   out = id
end if
st%out(key, slot) = out
end subroutine canon_tree

!> cvxpy's cumsum_canon: Y with Y(2:) - Y(:-1) == X(2:) and Y(1) == X(1) along the axis
recursive subroutine cumsum_canon(id, xid, out, cons, ncons)
integer, intent(in) :: id, xid
integer, intent(out) :: out
integer, allocatable, intent(inout) :: cons(:)
integer, intent(inout) :: ncons
type(expr) :: x, y
type(constraint) :: c1, c2
integer :: m, n
m = pool(id)%rows
n = pool(id)%cols
x%id = xid
if (pool(id)%ipar(1) == 1) then
   if (m == 1) then
      out = xid
      return
   end if
   y = variable(m, n)
   c1 = slice(x, 2, m, 1, n) == slice(y, 2, m, 1, n) - slice(y, 1, m - 1, 1, n)
   c2 = slice(y, 1, 1, 1, n) == slice(x, 1, 1, 1, n)
else
   if (n == 1) then
      out = xid
      return
   end if
   y = variable(m, n)
   c1 = slice(x, 1, m, 2, n) == slice(y, 1, m, 2, n) - slice(y, 1, m, 1, n - 1)
   c2 = slice(y, 1, m, 1, 1) == slice(x, 1, m, 1, 1)
end if
call push(cons, ncons, c1%id)
call push(cons, ncons, c2%id)
out = y%id
end subroutine cumsum_canon

recursive subroutine no_canon(k)
integer, intent(in) :: k
call raise_error(cvf_not_implemented, 'no canonicalizer for atom '//kind_name(k))
end subroutine no_canon

! ================================ the chain ==============================================

!> number of canonicalizations done so far (build_problem_data calls): a re-solve of a DPP
!> problem after a parameter change does not canonicalize again
recursive integer function num_canonicalizations()
num_canonicalizations = ncanon
end function num_canonicalizations

!> build the Clarabel data of the problem: minimize (sense = 1) or maximize (sense = -1)
!> objective obj subject to the constraints cons.  dpp: keep the parameters symbolic
!> (the problem must be DPP), the data are then evaluated for the current parameter values
!> and can be updated with apply_parameters.  allow_integer: accept boolean and integer
!> variables (their relaxation, for branch and bound).
recursive subroutine build_problem_data(obj, sense, cons, data, stat, errmsg, dpp, allow_integer)
type(expr), intent(in) :: obj
integer, intent(in) :: sense
type(constraint), intent(in) :: cons(:)
type(problem_data), intent(out) :: data
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
logical, intent(in), optional :: dpp, allow_integer
logical :: use_dpp, allow_int
integer :: np
type(cse_state) :: st
integer, allocatable :: c1(:), c2(:), user_c1(:), vars(:), fin(:), lowered(:)
integer, allocatable :: order(:), pos(:)
logical, allocatable :: seen(:)
integer :: n1, n2, nv, i, j, obj_c, id, nattr, nf, grp
logical :: quad_obj
type(expr) :: o
integer, parameter :: groups(6) = [c_zero, c_nonneg, c_soc, c_svec_psd, c_exp, c_pow3d]

if (present(stat)) stat = 0
if (nsize(obj) /= 1) then
   call raise_error(cvf_value_error, 'The objective must resolve to a scalar.', stat, errmsg)
   return
end if
! DCP check (cvxpy's Dcp2Cone.accepts after FlipObjective)
if (.not. problem_is_dcp(obj, sense, cons)) then
   call raise_error(cvf_type_error, 'Problem does not follow DCP rules.', stat, errmsg)
   return
end if
use_dpp = .false.
if (present(dpp)) use_dpp = dpp
allow_int = .false.
if (present(allow_integer)) allow_int = allow_integer
if (.not. allow_int) then
   do i = 1, size(cons)
      do j = 1, size(cpool(cons(i)%id)%args)
         call check_no_integer(cpool(cons(i)%id)%args(j), stat, errmsg)
      end do
   end do
   call check_no_integer(obj%id, stat, errmsg)
   if (present(stat)) then
      if (stat /= 0) return
   end if
end if
ncanon = ncanon + 1
canon_params = use_dpp

! FlipObjective
o = obj
if (sense < 0) o = neg(obj)
quad_obj = has_quadratic_term_id(o%id)
data%quad_obj = quad_obj

! Dcp2Cone: objective first, then each constraint as aux + [canonical]
call cse_init(st, quad_obj, use_dpp)
n1 = 0
call canon_tree(o%id, .true., st, obj_c, c1, n1)
allocate (user_c1(size(cons)))
do i = 1, size(cons)
   call canon_constraint(cons(i)%id, st, c1, n1, id)
   call push(c1, n1, id)
   user_c1(i) = n1
end do
canon_params = .false.

! CvxAttr2Constr: attribute constraints for the variables in order, placed first
allocate (seen(npool))
seen = .false.
nv = 0
call collect_leaves(obj_c, k_variable, vars, nv, seen)
do i = 1, n1
   do j = 1, size(cpool(c1(i))%args)
      call collect_leaves(cpool(c1(i))%args(j), k_variable, vars, nv, seen)
   end do
end do
n2 = 0
do i = 1, nv
   call attr_constraints(vars(i), c2, n2)
end do
nattr = n2
do i = 1, n1
   call push(c2, n2, c1(i))
end do

! lower to the cones (Equality -> Zero, Inequality -> NonNeg, NonPos -> NonNeg,
! PSD -> SvecPSD, SOC axis 1 -> axis 0)
allocate (lowered(n2))
do i = 1, n2
   lowered(i) = lower_constraint(c2(i))
end do

! variables of the final problem: objective, then constraints (cvxpy's InverseData)
deallocate (seen, vars)
allocate (seen(npool))
seen = .false.
nv = 0
call collect_leaves(obj_c, k_variable, vars, nv, seen)
do i = 1, n2
   do j = 1, size(cpool(c2(i))%args)
      call collect_leaves(cpool(c2(i))%args(j), k_variable, vars, nv, seen)
   end do
end do
if (nv == 0) allocate (vars(0))
data%var_ids = vars(1:nv)

! group the constraints by cone (stable)
allocate (order(n2), pos(n2))
nf = 0
do grp = 1, size(groups)
   do i = 1, n2
      if (cpool(lowered(i))%kind == groups(grp)) then
         nf = nf + 1
         order(nf) = i
         pos(i) = nf
      end if
   end do
end do
if (nf /= n2) call raise_error(cvf_not_implemented, 'unsupported constraint kind')
fin = lowered(order(1:nf))
data%final_cons = fin
data%user_cons = cons%id
allocate (data%user_final(size(cons)))
do i = 1, size(cons)
   data%user_final(i) = pos(nattr + user_c1(i))
end do

! parameters of the canonical problem (the order of theta)
data%parametrized = use_dpp
np = 0
if (use_dpp) then
   deallocate (seen)
   allocate (seen(npool))
   seen = .false.
   call collect_leaves(obj_c, k_parameter, vars, np, seen)
   do i = 1, nf
      do j = 1, size(cpool(fin(i))%args)
         call collect_leaves(cpool(fin(i))%args(j), k_parameter, vars, np, seen)
      end do
   end do
end if
if (np == 0) then
   allocate (data%param_ids(0))
else
   data%param_ids = vars(1:np)
end if
data%nparam = sum([(pool(data%param_ids(i))%rows*pool(data%param_ids(i))%cols, &
   i=1, size(data%param_ids))])

call stuff(obj_c, quad_obj, data)
call apply_parameters(data, stat, errmsg)
end subroutine build_problem_data

!> evaluate the data (A, b, q, P, offset) of a problem built by build_problem_data for the
!> current values of its parameters (cvxpy's ParamConeProg.apply_parameters)
recursive subroutine apply_parameters(data, stat, errmsg)
type(problem_data), intent(inout) :: data
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
real(kind=dp), allocatable :: theta(:), d(:)
integer :: i, off, id, sz
if (present(stat)) stat = 0
allocate (theta(0:data%nparam))
theta(0) = 1.0_dp
off = 0
do i = 1, size(data%param_ids)
   id = data%param_ids(i)
   sz = pool(id)%rows*pool(id)%cols
   if (.not. allocated(pool(id)%data)) then
      call raise_error(cvf_value_error, "A Parameter (whose name is '"//pool(id)%name// &
         "') does not have a value associated with it.", stat, errmsg)
      return
   end if
   theta(off + 1:off + sz) = vecf(pool(id)%data)
   off = off + sz
end do
call eval_tensor(data%ta, theta, data%a%nzval)
call eval_tensor(data%tb, theta, data%b)
call eval_tensor(data%tq, theta, data%q)
call eval_tensor(data%tp, theta, data%p%nzval)
allocate (d(1))
call eval_tensor(data%td, theta, d)
data%offset = d(1)
end subroutine apply_parameters

recursive subroutine eval_tensor(t, theta, out)
type(param_tensor), intent(in) :: t
real(kind=dp), intent(in) :: theta(0:)
real(kind=dp), intent(inout) :: out(:)
integer :: k
out = 0.0_dp
do k = 1, size(t%idx)
   out(t%idx(k)) = out(t%idx(k)) + t%v(k)*theta(t%sl(k))
end do
end subroutine eval_tensor

!> a vector tensor (idx = row or column of the slice triplets)
recursive function vec_tensor(st, use_col) result(t)
type(slice_triplets), intent(in) :: st
logical, intent(in) :: use_col
type(param_tensor) :: t
if (st%n == 0) then
   allocate (t%idx(0), t%sl(0), t%v(0))
   return
end if
if (use_col) then
   t%idx = st%c(1:st%n)
else
   t%idx = st%r(1:st%n)
end if
t%sl = st%s(1:st%n)
t%v = st%v(1:st%n)
end function vec_tensor

!> the sparsity pattern (m x n, union over the slices) and the tensor of its nonzeros
recursive subroutine matrix_tensor(st, m, n, a, t)
type(slice_triplets), intent(in) :: st
integer, intent(in) :: m, n
type(csc_matrix), intent(out) :: a
type(param_tensor), intent(out) :: t
integer :: k, lo, hi, mid, r
real(kind=dp), allocatable :: ones(:)
allocate (ones(st%n))
ones = 1.0_dp
if (st%n == 0) then
   a = csc_from_triplets(m, n, [integer ::], [integer ::], [real(kind=dp) ::])
   allocate (t%idx(0), t%sl(0), t%v(0))
   return
end if
a = csc_from_triplets(m, n, st%r(1:st%n), st%c(1:st%n), ones)
allocate (t%idx(st%n))
t%sl = st%s(1:st%n)
t%v = st%v(1:st%n)
do k = 1, st%n
   r = st%r(k)
   lo = a%colptr(st%c(k))
   hi = a%colptr(st%c(k) + 1) - 1
   do while (lo < hi)
      mid = (lo + hi)/2
      if (a%rowval(mid) < r) then
         lo = mid + 1
      else
         hi = mid
      end if
   end do
   t%idx(k) = lo
end do
end subroutine matrix_tensor

!> problem DCP: convex objective for minimize, concave for maximize, DCP constraints
recursive logical function problem_is_dcp(obj, sense, cons)
type(expr), intent(in) :: obj
integer, intent(in) :: sense
type(constraint), intent(in) :: cons(:)
integer :: i
if (sense > 0) then
   problem_is_dcp = is_convex_id(obj%id)
else
   problem_is_dcp = is_concave_id(obj%id)
end if
do i = 1, size(cons)
   problem_is_dcp = problem_is_dcp .and. con_is_dcp(cons(i))
end do
end function problem_is_dcp

recursive subroutine check_no_integer(id, stat, errmsg)
integer, intent(in) :: id
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
integer :: i
if (pool(id)%kind == k_variable) then
   if (pool(id)%boolean .or. pool(id)%integral) call raise_error(cvf_value_error, &
      'Clarabel cannot solve mixed-integer problems (boolean or integer variable '// &
      pool(id)%name//').', stat, errmsg)
   return
end if
do i = 1, size(pool(id)%args)
   call check_no_integer(pool(id)%args(i), stat, errmsg)
end do
end subroutine check_no_integer

!> canonicalize the arguments of constraint cid (aux constraints are appended to cons) and
!> return the canonical constraint
recursive subroutine canon_constraint(cid, st, cons, ncons, out)
integer, intent(in) :: cid
type(cse_state), intent(inout) :: st
integer, allocatable, intent(inout) :: cons(:)
integer, intent(inout) :: ncons
integer, intent(out) :: out
integer, allocatable :: args(:), newargs(:)
integer :: i, ai
logical :: changed
type(constraint) :: c
args = cpool(cid)%args
allocate (newargs(size(args)))
changed = .false.
do i = 1, size(args)
   call canon_tree(args(i), .false., st, ai, cons, ncons)
   newargs(i) = ai
   if (ai /= args(i)) changed = .true.
end do
if (changed) then
   if (allocated(cpool(cid)%alpha)) then
      c = new_constraint(cpool(cid)%kind, newargs, cpool(cid)%rows, cpool(cid)%cols, &
         axis=cpool(cid)%axis, alpha=cpool(cid)%alpha)
   else
      c = new_constraint(cpool(cid)%kind, newargs, cpool(cid)%rows, cpool(cid)%cols, &
         axis=cpool(cid)%axis)
   end if
   out = c%id
else
   out = cid
end if
end subroutine canon_constraint

!> constraints implied by the attributes of variable id (cvxpy's CvxAttr2Constr with
!> reduce_bounds and Leaf._bound_domain)
recursive subroutine attr_constraints(id, list, n)
integer, intent(in) :: id
integer, allocatable, intent(inout) :: list(:)
integer, intent(inout) :: n
type(expr) :: x
type(constraint) :: c
real(kind=dp), allocatable :: b(:, :)
x%id = id
if (pool(id)%psd) then
   c = psd(x)
   call push(list, n, c%id)
else if (pool(id)%nsd) then
   c = nsd(x)
   call push(list, n, c%id)
end if
if (pool(id)%nonneg) then
   c = x >= 0.0_dp
   call push(list, n, c%id)
end if
if (pool(id)%nonpos) then
   c = x <= 0.0_dp
   call push(list, n, c%id)
end if
if (allocated(pool(id)%lb)) then
   b = pool(id)%lb
   call bound_constraint(x, b, .true., list, n)
end if
if (allocated(pool(id)%ub)) then
   b = pool(id)%ub
   call bound_constraint(x, b, .false., list, n)
end if
end subroutine attr_constraints

!> x >= lb or x <= ub; array bounds select the finite entries in numpy's (row-major) order
recursive subroutine bound_constraint(x, bnd, lower, list, n)
type(expr), intent(in) :: x
real(kind=dp), intent(in) :: bnd(:, :)
logical, intent(in) :: lower
integer, allocatable, intent(inout) :: list(:)
integer, intent(inout) :: n
type(constraint) :: c
integer, allocatable :: lin(:)
real(kind=dp), allocatable :: vals(:)
integer :: i, j, m, k
logical :: fin
if (size(bnd) == 1 .and. nsize(x) /= 1) then
   if (lower) then
      fin = bnd(1, 1) > neg_inf()
      if (fin) c = x >= bnd(1, 1)
   else
      fin = bnd(1, 1) < pos_inf()
      if (fin) c = x <= bnd(1, 1)
   end if
   if (fin) call push(list, n, c%id)
   return
end if
if (size(bnd) == 1) then
   if (lower .and. bnd(1, 1) > neg_inf()) then
      c = x >= bnd(1, 1)
      call push(list, n, c%id)
   else if (.not. lower .and. bnd(1, 1) < pos_inf()) then
      c = x <= bnd(1, 1)
      call push(list, n, c%id)
   end if
   return
end if
m = size(bnd, 1)
allocate (lin(size(bnd)), vals(size(bnd)))
k = 0
do i = 1, m
   do j = 1, size(bnd, 2)
      if (lower) then
         fin = bnd(i, j) > neg_inf()
      else
         fin = bnd(i, j) < pos_inf()
      end if
      if (fin) then
         k = k + 1
         lin(k) = i + (j - 1)*m
         vals(k) = bnd(i, j)
      end if
   end do
end do
if (k == 0) return
if (lower) then
   c = select_entries(x, lin(1:k), k, 1) >= vals(1:k)
else
   c = select_entries(x, lin(1:k), k, 1) <= vals(1:k)
end if
call push(list, n, c%id)
end subroutine bound_constraint

!> the cone form of constraint cid (cvxpy's lower_equality, lower_ineq_to_nonneg,
!> NonPos -> NonNeg and PSD -> SvecPSD)
recursive integer function lower_constraint(cid) result(out)
integer, intent(in) :: cid
type(expr) :: a1, a2
type(constraint) :: c
integer :: k
k = cpool(cid)%kind
a1%id = cpool(cid)%args(1)
if (size(cpool(cid)%args) > 1) a2%id = cpool(cid)%args(2)
select case (k)
case (c_equality)
   c = new_constraint(c_zero, [sum_id(a1, neg(a2))], cpool(cid)%rows, cpool(cid)%cols)
case (c_inequality)
   c = new_constraint(c_nonneg, [sum_id(a2, neg(a1))], cpool(cid)%rows, cpool(cid)%cols)
case (c_nonpos)
   a2 = neg(a1)
   c = new_constraint(c_nonneg, [a2%id], cpool(cid)%rows, cpool(cid)%cols)
case (c_psd)
   c = new_constraint(c_svec_psd, [a1%id], nrows(a1)*(nrows(a1) + 1)/2, 1)
case (c_soc)
   if (cpool(cid)%axis == 1) then
      a2 = transpose(a2)
      c = new_constraint(c_soc, [a1%id, a2%id], cpool(cid)%rows, cpool(cid)%cols, axis=0)
   else
      out = cid
      return
   end if
case default
   out = cid
   return
end select
out = c%id
contains
   recursive integer function sum_id(a, b)
   type(expr), intent(in) :: a, b
   type(expr) :: e
   e = a + b
   sum_id = e%id
   end function sum_id
end function lower_constraint

! ================================ matrix stuffing ========================================

!> the cone expression coefficients [A_e | b_e] of a lowered constraint, rows in the order
!> of the solver's cone (cvxpy's format_constraints), with nx + 1 columns
recursive function cone_coeffs(cid, vm) result(g)
integer, intent(in) :: cid
type(var_map), intent(in) :: vm
type(csc_matrix) :: g
type(csc_matrix) :: st, perm
integer, allocatable :: args(:), r(:), c(:)
real(kind=dp), allocatable :: v(:)
integer :: k, i, j, nc, cs, xd, n, kk, tot
real(kind=dp) :: s2
args = cpool(cid)%args
k = cpool(cid)%kind
select case (k)
case (c_zero, c_nonneg)
   g = affine_coeffs(args(1), vm)
case (c_soc)
   nc = cpool(cid)%cols
   cs = cpool(cid)%rows
   xd = cs - 1
   st = stack2(affine_coeffs(args(1), vm), affine_coeffs(args(2), vm))
   tot = nc*cs
   allocate (r(tot), c(tot), v(tot))
   kk = 0
   do j = 1, nc
      kk = kk + 1
      r(kk) = (j - 1)*cs + 1
      c(kk) = j
      do i = 1, xd
         kk = kk + 1
         r(kk) = (j - 1)*cs + 1 + i
         c(kk) = nc + (j - 1)*xd + i
      end do
   end do
   v = 1.0_dp
   perm = csc_from_triplets(tot, tot, r, c, v)
   g = csc_matmul(perm, st)
case (c_svec_psd)
   n = pool(args(1))%rows
   s2 = sqrt(2.0_dp)
   allocate (r(n*n), c(n*n), v(n*n))
   kk = 0
   tot = 0
   do j = 1, n
      do i = 1, j
         tot = tot + 1
         if (i == j) then
            kk = kk + 1
            r(kk) = tot
            c(kk) = (j - 1)*n + i
            v(kk) = 1.0_dp
         else
            kk = kk + 1
            r(kk) = tot
            c(kk) = (j - 1)*n + i
            v(kk) = s2/2.0_dp
            kk = kk + 1
            r(kk) = tot
            c(kk) = (i - 1)*n + j
            v(kk) = s2/2.0_dp
         end if
      end do
   end do
   perm = csc_from_triplets(tot, n*n, r(1:kk), c(1:kk), v(1:kk))
   g = csc_matmul(perm, affine_coeffs(args(1), vm))
case (c_exp, c_pow3d)
   nc = cpool(cid)%cols
   st = stack2(stack2(affine_coeffs(args(1), vm), affine_coeffs(args(2), vm)), &
      affine_coeffs(args(3), vm))
   tot = 3*nc
   allocate (r(tot), c(tot), v(tot))
   kk = 0
   do j = 1, nc
      do i = 1, 3
         kk = kk + 1
         r(kk) = (j - 1)*3 + i
         c(kk) = (i - 1)*nc + j
      end do
   end do
   v = 1.0_dp
   perm = csc_from_triplets(tot, tot, r, c, v)
   g = csc_matmul(perm, st)
case default
   call raise_error(cvf_not_implemented, 'cone_coeffs: unsupported constraint')
end select
end function cone_coeffs

recursive function stack2(a, b) result(c)
type(csc_matrix), intent(in) :: a, b
type(csc_matrix) :: c
integer, allocatable :: r1(:), c1(:), r2(:), c2(:)
real(kind=dp), allocatable :: v1(:), v2(:)
call csc_get_triplets(a, r1, c1, v1)
call csc_get_triplets(b, r2, c2, v2)
c = csc_from_triplets(a%m + b%m, a%n, [r1, r2 + a%m], [c1, c2], [v1, v2])
end function stack2

!> objective and constraint data (ConeMatrixStuffing + ConicSolver.apply), as tensors in
!> the parameters (data%param_ids) when the problem is parametrized
recursive subroutine stuff(obj_c, quad_obj, data)
integer, intent(in) :: obj_c
logical, intent(in) :: quad_obj
type(problem_data), intent(inout) :: data
type(var_map) :: vm
type(csc_matrix) :: g
type(slice_triplets) :: at, bt, qt, dt, pt
integer, allocatable :: r(:), c(:)
real(kind=dp), allocatable :: v(:)
integer :: nx, i, k, m, nf, cid, kind, nc, ncone, j, ncp, sl, col
real(kind=dp) :: sgn
type(csc_matrix), allocatable :: gs(:)
type(cone_spec), allocatable :: cones(:)
vm = build_var_map(data%var_ids, params=data%param_ids)
nx = vm%nx
ncp = nx + 1
allocate (data%var_off(size(data%var_ids)))
do i = 1, size(data%var_ids)
   data%var_off(i) = vm%off(data%var_ids(i))
end do
! objective
if (quad_obj) then
   call quad_coeffs_param(obj_c, data%var_ids, data%param_ids, pt, qt, dt)
else
   g = affine_coeffs(obj_c, vm)
   call csc_get_triplets(g, r, c, v)
   do k = 1, size(r)
      sl = (c(k) - 1)/ncp
      col = mod(c(k) - 1, ncp) + 1
      if (col == ncp) then
         call strip_add(dt, 1, 1, sl, v(k))
      else
         call strip_add(qt, 1, col, sl, v(k))
      end if
   end do
end if
! constraints
nf = size(data%final_cons)
allocate (data%final_row(nf), gs(nf))
m = 0
do i = 1, nf
   gs(i) = cone_coeffs(data%final_cons(i), vm)
   data%final_row(i) = m
   m = m + gs(i)%m
end do
allocate (data%dims_soc(0), data%dims_psd(0), data%dims_p3d(0))
do i = 1, nf
   cid = data%final_cons(i)
   kind = cpool(cid)%kind
   call csc_get_triplets(gs(i), r, c, v)
   sgn = -1.0_dp
   if (kind == c_zero) sgn = 1.0_dp
   do k = 1, size(r)
      sl = (c(k) - 1)/ncp
      col = mod(c(k) - 1, ncp) + 1
      if (col == ncp) then
         call strip_add(bt, data%final_row(i) + r(k), 1, sl, -sgn*v(k))
      else
         call strip_add(at, data%final_row(i) + r(k), col, sl, sgn*v(k))
      end if
   end do
   select case (kind)
   case (c_zero)
      data%dims_zero = data%dims_zero + gs(i)%m
   case (c_nonneg)
      data%dims_nonneg = data%dims_nonneg + gs(i)%m
   case (c_soc)
      nc = cpool(cid)%cols
      data%dims_soc = [data%dims_soc, (cpool(cid)%rows, j=1, nc)]
   case (c_svec_psd)
      data%dims_psd = [data%dims_psd, pool(cpool(cid)%args(1))%rows]
   case (c_exp)
      data%dims_exp = data%dims_exp + cpool(cid)%cols
   case (c_pow3d)
      data%dims_p3d = [data%dims_p3d, cpool(cid)%alpha]
   end select
end do
call matrix_tensor(at, m, nx, data%a, data%ta)
call matrix_tensor(pt, nx, nx, data%p, data%tp)
data%tb = vec_tensor(bt, .false.)
data%tq = vec_tensor(qt, .true.)
data%td = vec_tensor(dt, .false.)
allocate (data%b(m), data%q(nx))
data%b = 0.0_dp
data%q = 0.0_dp
! cones in Clarabel order (cvxpy's dims_to_solver_cones)
ncone = 0
allocate (cones(2 + size(data%dims_soc) + size(data%dims_psd) + data%dims_exp + &
   size(data%dims_p3d)))
if (data%dims_zero > 0) then
   ncone = ncone + 1
   cones(ncone) = zero_cone(data%dims_zero)
end if
if (data%dims_nonneg > 0) then
   ncone = ncone + 1
   cones(ncone) = nonneg_cone(data%dims_nonneg)
end if
do i = 1, size(data%dims_soc)
   ncone = ncone + 1
   cones(ncone) = soc_cone(data%dims_soc(i))
end do
do i = 1, size(data%dims_psd)
   ncone = ncone + 1
   cones(ncone) = psd_triangle_cone(data%dims_psd(i))
end do
do i = 1, data%dims_exp
   ncone = ncone + 1
   cones(ncone) = cl_exp_cone()
end do
do i = 1, size(data%dims_p3d)
   ncone = ncone + 1
   cones(ncone) = pow_cone(data%dims_p3d(i))
end do
data%cones = cones(1:ncone)
end subroutine stuff

! ================================ solution recovery ======================================

!> store the values of the problem's variables from the solver's x (cvxpy's
!> ConeMatrixStuffing.invert and CvxAttr2Constr.invert with projection onto the attributes)
recursive subroutine recover_values(data, x)
type(problem_data), intent(in) :: data
real(kind=dp), intent(in) :: x(:)
integer :: i, id, off, n, m, k, ii, jj
real(kind=dp), allocatable :: v(:, :), t(:)
do i = 1, size(data%var_ids)
   id = data%var_ids(i)
   off = data%var_off(i)
   m = pool(id)%rows
   n = pool(id)%cols
   if (has_dim_reducing_attr(id)) then
      t = x(off + 1:off + m*(m + 1)/2)
      allocate (v(m, m))
      k = 0
      do ii = 1, m
         do jj = ii, m
            k = k + 1
            v(ii, jj) = t(k)
            v(jj, ii) = t(k)
         end do
      end do
   else
      v = reshape(x(off + 1:off + m*n), [m, n])
      if (pool(id)%nonneg .and. pool(id)%nonpos) then
         v = 0.0_dp
      else if (pool(id)%nonpos) then
         v = min(v, 0.0_dp)
      else if (pool(id)%nonneg) then
         v = max(v, 0.0_dp)
      else if (allocated(pool(id)%lb) .or. allocated(pool(id)%ub)) then
         if (allocated(pool(id)%lb)) then
            if (size(pool(id)%lb) == 1) then
               v = max(v, pool(id)%lb(1, 1))
            else
               v = max(v, pool(id)%lb)
            end if
         end if
         if (allocated(pool(id)%ub)) then
            if (size(pool(id)%ub) == 1) then
               v = min(v, pool(id)%ub(1, 1))
            else
               v = min(v, pool(id)%ub)
            end if
         end if
      end if
   end if
   call set_leaf_value_internal(id, v)
   deallocate (v)
end do
end subroutine recover_values

!> clear the values of the problem's variables (infeasible or unbounded problems)
recursive subroutine clear_values(data)
type(problem_data), intent(in) :: data
integer :: i
do i = 1, size(data%var_ids)
   call set_leaf_value_internal(data%var_ids(i))
end do
end subroutine clear_values

!> store the dual values of the problem's constraints from the solver's z
recursive subroutine recover_duals(data, z)
type(problem_data), intent(in) :: data
real(kind=dp), intent(in) :: z(:)
integer :: i, f, cid, r0, sz, n, k, ii, jj
real(kind=dp), allocatable :: d(:), full(:, :)
real(kind=dp) :: s2
s2 = sqrt(2.0_dp)
do i = 1, size(data%user_cons)
   f = data%user_final(i)
   cid = data%final_cons(f)
   r0 = data%final_row(f)
   if (f < size(data%final_cons)) then
      sz = data%final_row(f + 1) - r0
   else
      sz = size(z) - r0
   end if
   d = z(r0 + 1:r0 + sz)
   if (cpool(cid)%kind == c_svec_psd) then
      n = pool(cpool(cid)%args(1))%rows
      allocate (full(n, n))
      k = 0
      do jj = 1, n
         do ii = 1, jj
            k = k + 1
            if (ii == jj) then
               full(ii, jj) = d(k)
            else
               full(ii, jj) = d(k)/s2
               full(jj, ii) = d(k)/s2
            end if
         end do
      end do
      d = vecf(full)
      deallocate (full)
   end if
   call set_dual_internal(data%user_cons(i), d)
end do
end subroutine recover_duals

end module cvf_canon
