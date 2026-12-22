!> Power atoms: power (any real p), square, sqrt, inv_pos, huber, geo_mean (weighted, with
!> dim), harmonic_mean and inv_prod, with their DCP rules, numeric values and canonicalizers
!> (conic, and quadratic for power with p = 2 and huber).  Translated from cvxpy
!> atoms/elementwise/{power,square,sqrt,inv_pos,huber}.py, atoms/{geo_mean,harmonic_mean,
!> inv_prod}.py, reductions/dcp2cone/canonicalizers/{power,huber,geo_mean}_canon.py and
!> canonicalizers/quad/{power,huber}_canon.py (cvxpy 1.9.4).
!>
!> power(x, p) is cvxpy's PowerApprox by default: p is replaced by the rational p_used of
!> pow_high (p > 1), pow_mid (0 < p < 1) or pow_neg (p < 0) and the canonicalization uses the
!> SOC tree of gm_constrs; approx = .false. gives cvxpy's Power with power cones.
!> geo_mean is cvxpy's GeoMeanApprox (SOC); the exact version (PowConeND) is not translated.
module cvf_atoms_power
use cvf_kinds, only: dp, raise_error, cvf_value_error, cvf_not_implemented
use cvf_sparse, only: csc_matrix, csc_identity
use cvf_expression
use cvf_atoms_affine
use cvf_constraint
use cvf_canon, only: register_canon
use cvf_atoms_quad, only: symbolic_quad_form
use cvf_atoms_pwl, only: abs_canon_expr, reduce_shape, reduce_dim
use cvf_atoms_norm, only: pnorm
use cvf_power_tools
implicit none
private

public :: power, square, sqrt, inv_pos, huber, geo_mean, harmonic_mean, inv_prod

integer, save :: k_power = 0, k_huber = 0, k_geo_mean = 0

interface sqrt
   module procedure sqrt_e
end interface
interface geo_mean
   module procedure geo_mean_e, geo_mean_r, geo_mean_i
end interface

contains

recursive subroutine init_atoms()
type(atom_rules) :: r
if (k_power > 0) return
r = atom_rules()
r%name = 'power'
r%atom_convex => power_convex
r%atom_concave => power_concave
r%incr => power_incr
r%decr => power_decr
r%sign => power_sign
r%numeric => power_numeric
r%quadratic => power_quadratic
r%quad_term => power_quad_term
k_power = register_atom(r)
call register_canon(k_power, cone=power_cone_canon, quad=power_quad_canon)
r = atom_rules()
r%name = 'huber'
r%atom_convex => always
r%atom_concave => never
r%incr => arg_nonneg
r%decr => arg_nonpos
r%sign => nonneg_sign
r%numeric => huber_numeric
r%quadratic => huber_quadratic
r%quad_term => always
k_huber = register_atom(r)
call register_canon(k_huber, cone=huber_cone_canon, quad=huber_quad_canon)
r = atom_rules()
r%name = 'geo_mean'
r%atom_convex => geo_mean_convex
r%atom_concave => always
r%incr => yes
r%decr => no
r%sign => nonneg_sign
r%numeric => geo_mean_numeric
k_geo_mean = register_atom(r)
call register_canon(k_geo_mean, cone=geo_mean_canon)
end subroutine init_atoms

recursive logical function always(id)
integer, intent(in) :: id
always = .true.
if (.false.) always = id > 0
end function always

recursive logical function never(id)
integer, intent(in) :: id
never = .false.
if (.false.) never = id > 0
end function never

recursive logical function yes(id, i)
integer, intent(in) :: id, i
yes = .true.
if (.false.) yes = id + i > 0
end function yes

recursive logical function no(id, i)
integer, intent(in) :: id, i
no = .false.
if (.false.) no = id + i > 0
end function no

recursive logical function arg_nonneg(id, i)
integer, intent(in) :: id, i
arg_nonneg = is_nonneg_id(pool(id)%args(1))
if (.false.) arg_nonneg = i > 0
end function arg_nonneg

recursive logical function arg_nonpos(id, i)
integer, intent(in) :: id, i
arg_nonpos = is_nonpos_id(pool(id)%args(1))
if (.false.) arg_nonpos = i > 0
end function arg_nonpos

recursive subroutine nonneg_sign(id, nn, np)
integer, intent(in) :: id
logical, intent(out) :: nn, np
nn = .true.
np = .false.
if (.false.) nn = id > 0
end subroutine nonneg_sign

recursive function ones(m, n) result(e)
integer, intent(in) :: m, n
type(expr) :: e
real(kind=dp), allocatable :: a(:, :)
allocate (a(m, n))
a = 1.0_dp
e = constant(a)
end function ones

!> the variable of a quadratic term: x itself if a variable without a dimension-reducing
!> attribute, otherwise a new variable t with x == t
recursive subroutine quad_variable(x, t, cons)
type(expr), intent(in) :: x
type(expr), intent(out) :: t
type(constraint), allocatable, intent(out) :: cons(:)
if (pool(x%id)%kind == k_variable .and. .not. has_dim_reducing_attr(x%id)) then
   t = x
   allocate (cons(0))
else
   t = variable(nrows(x), ncols(x))
   cons = [x == t]
end if
end subroutine quad_variable

! ================================ power ==================================================

!> x^p elementwise (cvxpy's power): convex for p <= 0 or p >= 1, concave for 0 <= p <= 1;
!> for p not an even integer the domain is x >= 0 (enforced by the canonicalization).
!> approx (default .true.): cvxpy's PowerApprox, p replaced by a rational with denominator
!> up to max_denom (default 1024), SOC constraints; .false.: power cones.
recursive type(expr) function power(x, p, max_denom, approx) result(e)
type(expr), intent(in) :: x
real(kind=dp), intent(in) :: p
integer, intent(in), optional :: max_denom
logical, intent(in), optional :: approx
integer :: md
logical :: apx
type(fraction) :: pu, w(2)
call init_atoms()
md = 1024
if (present(max_denom)) md = max_denom
apx = .true.
if (present(approx)) apx = approx
if (apx) then
   if (p > 1.0_dp) then
      call pow_high(p, md, .true., pu, w)
   else if (p > 0.0_dp .and. p < 1.0_dp) then
      call pow_mid(p, md, .true., pu, w)
   else if (p < 0.0_dp) then
      call pow_neg(p, md, .true., pu, w)
   else
      pu = frac_of_real(p)
      w = [frac(0), frac(0)]
   end if
   e%id = new_node(k_power, nrows(x), ncols(x), args=[x%id], ipar=[1, int(pu%num), &
      int(pu%den), int(w(1)%num), int(w(1)%den), int(w(2)%num), int(w(2)%den)], &
      rpar=[frac_to_real(pu), p])
else
   e%id = new_node(k_power, nrows(x), ncols(x), args=[x%id], ipar=[0], rpar=[p, p])
end if
end function power

!> x^2 elementwise
recursive type(expr) function square(x) result(e)
type(expr), intent(in) :: x
e = power(x, 2.0_dp)
end function square

!> sqrt(x) elementwise (concave, x >= 0)
recursive type(expr) function sqrt_e(x) result(e)
type(expr), intent(in) :: x
e = power(x, 0.5_dp)
end function sqrt_e

!> 1/x elementwise (convex, x > 0)
recursive type(expr) function inv_pos(x) result(e)
type(expr), intent(in) :: x
e = power(x, -1.0_dp)
end function inv_pos

recursive real(kind=dp) function p_used(id)
integer, intent(in) :: id
p_used = pool(id)%rpar(1)
end function p_used

recursive real(kind=dp) function p_orig(id)
integer, intent(in) :: id
p_orig = pool(id)%rpar(2)
end function p_orig

!> p_used is an integer power of 2 (cvxpy's is_power2 on the int returned by pow_high)
recursive logical function p_power2(id)
integer, intent(in) :: id
real(kind=dp) :: p
integer(kind=i8) :: k
p = p_used(id)
p_power2 = .false.
if (p >= 1.0_dp .and. p == aint(p) .and. p < 1.0e18_dp) then
   k = int(p, i8)
   p_power2 = is_power2(k)
end if
end function p_power2

recursive logical function power_convex(id)
integer, intent(in) :: id
power_convex = p_orig(id) <= 0.0_dp .or. p_orig(id) >= 1.0_dp
end function power_convex

recursive logical function power_concave(id)
integer, intent(in) :: id
power_concave = p_orig(id) >= 0.0_dp .and. p_orig(id) <= 1.0_dp
end function power_concave

recursive logical function power_incr(id, i)
integer, intent(in) :: id, i
real(kind=dp) :: p
p = p_used(id)
if (p >= 0.0_dp .and. p <= 1.0_dp) then
   power_incr = .true.
else if (p > 1.0_dp) then
   if (p_power2(id)) then
      power_incr = is_nonneg_id(pool(id)%args(i))
   else
      power_incr = .true.
   end if
else
   power_incr = .false.
end if
end function power_incr

recursive logical function power_decr(id, i)
integer, intent(in) :: id, i
real(kind=dp) :: p
p = p_used(id)
if (p <= 0.0_dp) then
   power_decr = .true.
else if (p > 1.0_dp) then
   if (p_power2(id)) then
      power_decr = is_nonpos_id(pool(id)%args(i))
   else
      power_decr = .false.
   end if
else
   power_decr = .false.
end if
end function power_decr

recursive subroutine power_sign(id, nn, np)
integer, intent(in) :: id
logical, intent(out) :: nn, np
if (p_orig(id) == 1.0_dp) then
   nn = is_nonneg_id(pool(id)%args(1))
   np = is_nonpos_id(pool(id)%args(1))
else
   nn = .true.
   np = .false.
end if
end subroutine power_sign

recursive logical function power_quadratic(id)
integer, intent(in) :: id
real(kind=dp) :: p
p = p_used(id)
if (p == 0.0_dp) then
   power_quadratic = .true.
else if (p == 1.0_dp) then
   power_quadratic = is_quadratic_id(pool(id)%args(1))
else if (p == 2.0_dp) then
   power_quadratic = is_affine_id(pool(id)%args(1))
else
   power_quadratic = is_constant_id(pool(id)%args(1))
end if
end function power_quadratic

recursive logical function power_quad_term(id)
integer, intent(in) :: id
real(kind=dp) :: p
p = p_used(id)
if (p == 1.0_dp) then
   power_quad_term = has_quadratic_term_id(pool(id)%args(1))
else
   power_quad_term = p == 2.0_dp
end if
end function power_quad_term

recursive function power_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
real(kind=dp) :: p
p = p_orig(id)
if (p == aint(p) .and. abs(p) < 1.0e9_dp) then
   v = vals(1)%a**nint(p)
else
   v = vals(1)%a**p
end if
end function power_numeric

!> cvxpy's power_approx_canon / power_exact_canon
recursive subroutine power_cone_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
type(expr) :: x, t, one
type(fraction) :: w(2)
real(kind=dp) :: p
integer :: m, n
logical :: apx
x = args(1)
p = p_used(id)
m = pool(id)%rows
n = pool(id)%cols
apx = pool(id)%ipar(1) == 1
if (apx) w = [frac(pool(id)%ipar(4), pool(id)%ipar(5)), frac(pool(id)%ipar(6), &
   pool(id)%ipar(7))]
if (p == 1.0_dp) then
   out = x
   allocate (cons(0))
   return
end if
one = ones(m, n)
if (p == 0.0_dp) then
   out = one
   allocate (cons(0))
   return
end if
t = variable(m, n)
if (apx) then
   if (p > 0.0_dp .and. p < 1.0_dp) then
      cons = gm_constrs(t, [x, one], w)
   else if (p > 1.0_dp) then
      cons = gm_constrs(x, [t, one], w)
   else
      cons = gm_constrs(one, [x, t], w)
   end if
else
   if (p > 0.0_dp .and. p < 1.0_dp) then
      cons = powcone_constrs(t, [x, one], p)
   else if (p > 1.0_dp) then
      cons = powcone_constrs(x, [t, one], 1.0_dp/p)
      if (modulo(p, 2.0_dp) /= 0.0_dp) cons = [cons, x >= 0.0_dp]
   else
      cons = powcone_constrs(one, [x, t], p/(p - 1.0_dp))
   end if
end if
out = t
end subroutine power_cone_canon

!> cvxpy's quad power_canon: SymbolicQuadForm(x, I) for p = 2 (cone path for other p)
recursive subroutine power_quad_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
type(expr) :: t
real(kind=dp) :: p
p = p_used(id)
if (p == 2.0_dp) then
   call quad_variable(args(1), t, cons)
   out = symbolic_quad_form(t, csc_identity(nsize(t)), 1, .true.)
else
   call power_cone_canon(id, args, out, cons)
end if
end subroutine power_quad_canon

! ================================ huber ==================================================

!> the Huber function elementwise (cvxpy's huber, twice scipy's): x^2 for |x| <= M,
!> 2 M |x| - M^2 otherwise; M >= 0 (default 1)
recursive type(expr) function huber(x, m) result(e)
type(expr), intent(in) :: x
real(kind=dp), intent(in), optional :: m
real(kind=dp) :: mm
call init_atoms()
mm = 1.0_dp
if (present(m)) mm = m
if (mm < 0.0_dp) call raise_error(cvf_value_error, &
   'M must be a non-negative scalar constant or Parameter.')
e%id = new_node(k_huber, nrows(x), ncols(x), args=[x%id], rpar=[mm])
end function huber

recursive logical function huber_quadratic(id)
integer, intent(in) :: id
huber_quadratic = is_affine_id(pool(id)%args(1))
end function huber_quadratic

recursive function huber_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
real(kind=dp) :: m
m = pool(id)%rpar(1)
v = merge(vals(1)%a**2, 2.0_dp*m*abs(vals(1)%a) - m**2, abs(vals(1)%a) <= m)
end function huber_numeric

!> cvxpy's huber_canon: n^2 + 2 M |s| with x == s + n (n^2 by the SOC of power_approx_canon,
!> or SymbolicQuadForm on the quadratic path)
recursive subroutine huber_canon(id, args, out, cons, quad)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
logical, intent(in) :: quad
type(expr) :: nv, s, n2, abs_s
type(constraint), allocatable :: csq(:), cabs(:)
real(kind=dp) :: m
integer :: r, c
m = pool(id)%rpar(1)
r = pool(id)%rows
c = pool(id)%cols
nv = variable(r, c)
s = variable(r, c)
if (quad) then
   n2 = symbolic_quad_form(nv, csc_identity(r*c), 1, .true.)
   allocate (csq(0))
else
   n2 = variable(r, c)
   csq = gm_constrs(nv, [n2, ones(r, c)], [frac(1, 2), frac(1, 2)])
end if
call abs_canon_expr(s, abs_s, cabs)
out = n2 + (2.0_dp*m)*abs_s
cons = [csq, cabs, args(1) == s + nv]
end subroutine huber_canon

recursive subroutine huber_cone_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
call huber_canon(id, args, out, cons, .false.)
end subroutine huber_cone_canon

recursive subroutine huber_quad_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
call huber_canon(id, args, out, cons, .true.)
end subroutine huber_quad_canon

! ================================ geo_mean ===============================================

!> the geometric mean of the entries of x (concave, x >= 0), or along dim
recursive type(expr) function geo_mean_e(x, dim, keepdims, max_denom, approx) result(e)
type(expr), intent(in) :: x
integer, intent(in), optional :: dim, max_denom
logical, intent(in), optional :: keepdims, approx
integer :: d, nred, i
d = reduce_dim(x, dim)
nred = reduced_size(x, d)
e = geo_mean_w(x, [(1.0_dp, i=1, nred)], .true., dim, keepdims, max_denom, approx)
end function geo_mean_e

!> the weighted geometric mean prod x_i^(p_i/sum(p)), real weights p >= 0 (cvxpy's float
!> weights: each p_i/sum(p) is approximated by a fraction with denominator <= max_denom)
recursive type(expr) function geo_mean_r(x, p, dim, keepdims, max_denom, approx) result(e)
type(expr), intent(in) :: x
real(kind=dp), intent(in) :: p(:)
integer, intent(in), optional :: dim, max_denom
logical, intent(in), optional :: keepdims, approx
e = geo_mean_w(x, p, .false., dim, keepdims, max_denom, approx)
end function geo_mean_r

!> the weighted geometric mean with integer weights p >= 0 (represented exactly)
recursive type(expr) function geo_mean_i(x, p, dim, keepdims, max_denom, approx) result(e)
type(expr), intent(in) :: x
integer, intent(in) :: p(:)
integer, intent(in), optional :: dim, max_denom
logical, intent(in), optional :: keepdims, approx
e = geo_mean_w(x, real(p, dp), .true., dim, keepdims, max_denom, approx)
end function geo_mean_i

recursive integer function reduced_size(x, d) result(n)
type(expr), intent(in) :: x
integer, intent(in) :: d
select case (d)
case (0)
   n = nsize(x)
case (1)
   n = nrows(x)
case default
   n = ncols(x)
end select
end function reduced_size

recursive type(expr) function geo_mean_w(x, p, int_weights, dim, keepdims, max_denom, approx) result(e)
type(expr), intent(in) :: x
real(kind=dp), intent(in) :: p(:)
logical, intent(in) :: int_weights
integer, intent(in), optional :: dim, max_denom
logical, intent(in), optional :: keepdims, approx
integer :: d, nred, md, m, n, i
logical :: keep
type(fraction), allocatable :: w(:)
integer, allocatable :: kmask(:)
call init_atoms()
if (present(approx)) then
   if (.not. approx) call raise_error(cvf_not_implemented, &
      'geo_mean: the exact version (PowConeND) is not translated; use approx')
end if
md = 1024
if (present(max_denom)) md = max_denom
keep = .false.
if (present(keepdims)) keep = keepdims
d = reduce_dim(x, dim)
nred = reduced_size(x, d)
if (size(p) /= nred) call raise_error(cvf_value_error, &
   'x and p must have the same number of elements.')
if (any(p < 0.0_dp) .or. sum(p) <= 0.0_dp) call raise_error(cvf_value_error, &
   'powers must be nonnegative and not all zero.')
kmask = merge(1, 0, p > 0.0_dp)
w = fracify(pack(p, p > 0.0_dp), md, int_weights)
call reduce_shape(nrows(x), ncols(x), d, keep, m, n)
e%id = new_node(k_geo_mean, m, n, args=[x%id], ipar=[d, merge(1, 0, keep), size(w), &
   (int(w(i)%num), i=1, size(w)), (int(w(i)%den), i=1, size(w)), nred, kmask])
end function geo_mean_w

!> the weights and the kept entries of a geo_mean node
recursive subroutine gm_data(id, w, kept)
integer, intent(in) :: id
type(fraction), allocatable, intent(out) :: w(:)
integer, allocatable, intent(out) :: kept(:)
integer :: nw, nred, i
integer, allocatable :: ip(:)
ip = pool(id)%ipar
nw = ip(3)
allocate (w(nw))
do i = 1, nw
   w(i) = frac(ip(3 + i), ip(3 + nw + i))
end do
nred = ip(4 + 2*nw)
kept = pack([(i, i=1, nred)], ip(5 + 2*nw:4 + 2*nw + nred) == 1)
end subroutine gm_data

recursive logical function geo_mean_convex(id)
integer, intent(in) :: id
geo_mean_convex = pool(id)%ipar(3) == 1
end function geo_mean_convex

recursive function geo_mean_numeric(id, vals) result(v)
integer, intent(in) :: id
type(dense_array), intent(in) :: vals(:)
real(kind=dp), allocatable :: v(:, :)
type(fraction), allocatable :: w(:)
integer, allocatable :: kept(:)
real(kind=dp), allocatable :: a(:, :), r(:), wr(:)
integer :: d, j
call gm_data(id, w, kept)
wr = frac_to_real(w)
d = pool(id)%ipar(1)
a = vals(1)%a
select case (d)
case (0)
   r = [product(pack_kept(reshape(a, [size(a)]))**wr)]
case (1)
   allocate (r(size(a, 2)))
   do j = 1, size(a, 2)
      r(j) = product(pack_kept(a(:, j))**wr)
   end do
case default
   allocate (r(size(a, 1)))
   do j = 1, size(a, 1)
      r(j) = product(pack_kept(a(j, :))**wr)
   end do
end select
v = reshape(r, [pool(id)%rows, pool(id)%cols])
contains
   recursive function pack_kept(x) result(y)
   real(kind=dp), intent(in) :: x(:)
   real(kind=dp), allocatable :: y(:)
   y = x(kept)
   end function pack_kept
end function geo_mean_numeric

!> cvxpy's geo_mean_approx_canon: t with gm_constrs(t, [kept rows of the aligned x], w)
recursive subroutine geo_mean_canon(id, args, out, cons)
integer, intent(in) :: id
type(expr), intent(in) :: args(:)
type(expr), intent(out) :: out
type(constraint), allocatable, intent(out) :: cons(:)
type(fraction), allocatable :: w(:)
integer, allocatable :: kept(:)
type(expr), allocatable :: xl(:)
type(expr) :: x, t
integer :: d, m, n, rm, rn, i
call gm_data(id, w, kept)
d = pool(id)%ipar(1)
rm = pool(id)%rows
rn = pool(id)%cols
x = args(1)
m = nrows(x)
n = ncols(x)
allocate (xl(size(kept)))
do i = 1, size(kept)
   select case (d)
   case (0)
      xl(i) = index(x, kept(i))
   case (1)
      xl(i) = reshape(slice(x, kept(i), kept(i), 1, n), [n, 1])
   case default
      xl(i) = slice(x, 1, m, kept(i), kept(i))
   end select
end do
if (size(w) == 1) then
   out = xl(1)
   allocate (cons(0))
else
   t = variable(nrows(xl(1)), 1)
   cons = gm_constrs(t, xl, w)
   out = t
end if
if (nrows(out) /= rm .or. ncols(out) /= rn) out = reshape(out, [rm, rn])
end subroutine geo_mean_canon

!> cvxpy's harmonic_mean(x) = size(x) pnorm(x, -1)
recursive type(expr) function harmonic_mean(x) result(e)
type(expr), intent(in) :: x
e = real(nsize(x), dp)*pnorm(x, -1.0_dp)
end function harmonic_mean

!> cvxpy's inv_prod(x) = power(geo_mean(x), -size(x)): the reciprocal of the product of the
!> entries of x > 0
recursive type(expr) function inv_prod(x) result(e)
type(expr), intent(in) :: x
e = power(geo_mean(x), -real(nsize(x), dp))
end function inv_prod

end module cvf_atoms_power
