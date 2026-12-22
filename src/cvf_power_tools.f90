!> Rational approximation of exponents and weights and the second-order-cone representation
!> of weighted geometric means.  Translated from cvxpy utilities/power_tools.py (gm, gm_constrs,
!> powcone_constrs, pow_high, pow_mid, pow_neg, is_power2, is_dyad, is_weight, fracify,
!> make_frac, dyad_completion, next_pow2, split, decompose) and Python's
!> fractions.Fraction (exact conversion of a double, limit_denominator).
!>
!> Fractions hold 64-bit numerators and denominators; intermediate products use 128-bit
!> integers, so that the exact value of any double that is not tiny or huge (binary exponent
!> within +-60) can be converted, as Python's Fraction(float) does.
!>
!> gm_constrs(t, x_list, w) builds the constraints t <= x_1^w_1 ... x_n^w_n with the dyadic
!> completion of w and its decomposition tree, one 3-dimensional SOC (gm) per internal node of
!> the tree, in the order of cvxpy (the tree is built breadth first and its nodes are visited in
!> insertion order), so that the stuffed data match cvxpy's.
module cvf_power_tools
use cvf_kinds, only: dp, raise_error, cvf_value_error
use cvf_expression
use cvf_atoms_affine
use cvf_constraint
implicit none
private

integer, parameter :: i8 = selected_int_kind(18)
integer, parameter :: i16 = selected_int_kind(30)

!> a rational number num/den in lowest terms, den > 0
type, public :: fraction
   integer(kind=i8) :: num = 0
   integer(kind=i8) :: den = 1
end type fraction

public :: i8, frac, frac_of_real, frac_limit_real, frac_to_real, frac_add, frac_sub, &
   frac_mul, frac_div, frac_eq, frac_lt, frac_is_int, pow_high, pow_mid, pow_neg, fracify, &
   dyad_completion, gm, gm_constrs, powcone_constrs, next_pow2, is_power2

contains

! ================================ fractions ==============================================

pure recursive function gcd16(a, b) result(g)
integer(kind=i16), intent(in) :: a, b
integer(kind=i16) :: g
if (b == 0) then
   g = abs(a)
else
   g = gcd16(b, modulo(a, b))
end if
end function gcd16

!> the fraction n/d reduced to lowest terms (128-bit input)
recursive function make16(n, d) result(f)
integer(kind=i16), intent(in) :: n, d
type(fraction) :: f
integer(kind=i16) :: g, nn, dd
if (d == 0) call raise_error(cvf_value_error, 'fraction: zero denominator')
nn = n
dd = d
if (dd < 0) then
   nn = -nn
   dd = -dd
end if
g = gcd16(nn, dd)
if (g > 1) then
   nn = nn/g
   dd = dd/g
end if
if (abs(nn) > huge(1_i8) .or. dd > huge(1_i8)) &
   call raise_error(cvf_value_error, 'fraction: numerator or denominator too large')
f%num = int(nn, i8)
f%den = int(dd, i8)
end function make16

!> the fraction n/d (Python's Fraction(n, d))
recursive function frac(n, d) result(f)
integer, intent(in) :: n
integer, intent(in), optional :: d
type(fraction) :: f
integer(kind=i16) :: dd
dd = 1
if (present(d)) dd = d
f = make16(int(n, i16), dd)
end function frac

!> the exact value of a double as num/den (128-bit), Python's Fraction(float)
recursive subroutine exact16(x, n, d)
real(kind=dp), intent(in) :: x
integer(kind=i16), intent(out) :: n, d
integer :: e
integer(kind=i16) :: m
if (x == 0.0_dp) then
   n = 0
   d = 1
   return
end if
e = exponent(x) - digits(x)
m = int(scale(abs(x), digits(x) - exponent(x)), i16)
if (x < 0.0_dp) m = -m
if (e >= 0) then
   if (e > 60) call raise_error(cvf_value_error, 'fraction: value too large')
   n = m*2_i16**e
   d = 1
else
   do while (e < 0 .and. modulo(m, 2_i16) == 0)
      m = m/2
      e = e + 1
   end do
   if (-e > 120) call raise_error(cvf_value_error, 'fraction: value too small')
   n = m
   d = 2_i16**(-e)
end if
end subroutine exact16

!> the exact value of a double (fails if it does not fit 64 bits)
recursive function frac_of_real(x) result(f)
real(kind=dp), intent(in) :: x
type(fraction) :: f
integer(kind=i16) :: n, d
call exact16(x, n, d)
f = make16(n, d)
end function frac_of_real

!> Python's Fraction.limit_denominator applied to the exact n/d (d > 0, lowest terms)
recursive function limit16(n0, d0, max_den) result(f)
integer(kind=i16), intent(in) :: n0, d0
integer, intent(in) :: max_den
type(fraction) :: f
integer(kind=i16) :: p0, q0, p1, q1, n, d, a, q2, k, t, md, g
md = max_den
g = gcd16(n0, d0)
if (d0/g <= md) then
   f = make16(n0, d0)
   return
end if
p0 = 0
q0 = 1
p1 = 1
q1 = 0
n = n0/g
d = d0/g
do
   a = floor_div(n, d)
   q2 = q0 + a*q1
   if (q2 > md) exit
   t = p0
   p0 = p1
   q0 = q1
   p1 = t + a*p1
   q1 = q2
   t = n
   n = d
   d = t - a*d
end do
k = floor_div(md - q0, q1)
if (2*d*(q0 + k*q1) <= d0/g) then
   f = make16(p1, q1)
else
   f = make16(p0 + k*p1, q0 + k*q1)
end if
end function limit16

pure integer(kind=i16) function floor_div(a, b)
integer(kind=i16), intent(in) :: a, b
floor_div = a/b
if (modulo(a, b) /= 0 .and. ((a < 0) .neqv. (b < 0))) floor_div = floor_div - 1
end function floor_div

!> Fraction(x).limit_denominator(max_den) for a double x
recursive function frac_limit_real(x, max_den) result(f)
real(kind=dp), intent(in) :: x
integer, intent(in) :: max_den
type(fraction) :: f
integer(kind=i16) :: n, d
call exact16(x, n, d)
f = limit16(n, d, max_den)
end function frac_limit_real

!> f.limit_denominator(max_den)
recursive function frac_limit(f0, max_den) result(f)
type(fraction), intent(in) :: f0
integer, intent(in) :: max_den
type(fraction) :: f
f = limit16(int(f0%num, i16), int(f0%den, i16), max_den)
end function frac_limit

elemental real(kind=dp) function frac_to_real(f)
type(fraction), intent(in) :: f
frac_to_real = real(f%num, dp)/real(f%den, dp)
end function frac_to_real

recursive function frac_add(a, b) result(f)
type(fraction), intent(in) :: a, b
type(fraction) :: f
f = make16(int(a%num, i16)*b%den + int(b%num, i16)*a%den, int(a%den, i16)*b%den)
end function frac_add

recursive function frac_sub(a, b) result(f)
type(fraction), intent(in) :: a, b
type(fraction) :: f
f = make16(int(a%num, i16)*b%den - int(b%num, i16)*a%den, int(a%den, i16)*b%den)
end function frac_sub

recursive function frac_mul(a, b) result(f)
type(fraction), intent(in) :: a, b
type(fraction) :: f
f = make16(int(a%num, i16)*b%num, int(a%den, i16)*b%den)
end function frac_mul

recursive function frac_div(a, b) result(f)
type(fraction), intent(in) :: a, b
type(fraction) :: f
f = make16(int(a%num, i16)*b%den, int(a%den, i16)*b%num)
end function frac_div

elemental logical function frac_eq(a, b)
type(fraction), intent(in) :: a, b
frac_eq = a%num == b%num .and. a%den == b%den
end function frac_eq

elemental logical function frac_lt(a, b)
type(fraction), intent(in) :: a, b
frac_lt = int(a%num, i16)*b%den < int(b%num, i16)*a%den
end function frac_lt

elemental logical function frac_is_int(a)
type(fraction), intent(in) :: a
frac_is_int = a%den == 1
end function frac_is_int

!> is n a positive integer power of 2
elemental logical function is_power2(n)
integer(kind=i8), intent(in) :: n
is_power2 = n > 0 .and. iand(n, n - 1) == 0
end function is_power2

!> first power of 2 >= n
elemental integer(kind=i8) function next_pow2(n)
integer(kind=i8), intent(in) :: n
next_pow2 = 1
do while (next_pow2 < n)
   next_pow2 = 2*next_pow2
end do
end function next_pow2

! ================================ exponents ==============================================

!> cvxpy's pow_high (p > 1): the approximation p_used of p, and the weights w = (1/p_used,
!> 1 - 1/p_used) of x <= t^(1/p) 1^(1-1/p).  approx = .false. keeps p (as an exact fraction).
recursive subroutine pow_high(p, max_den, approx, p_used, w)
real(kind=dp), intent(in) :: p
integer, intent(in) :: max_den
logical, intent(in) :: approx
type(fraction), intent(out) :: p_used, w(2)
type(fraction) :: q, f
integer(kind=i16) :: n, d
if (.not. (p > 1.0_dp)) call raise_error(cvf_value_error, 'pow_high: p must be > 1')
if (approx) then
   call exact16(p, n, d)
   q = limit16(d, n, max_den)               ! Fraction(1/Fraction(p)).limit_denominator
   p_used = frac_div(frac(1), q)
   w = [q, frac_sub(frac(1), q)]
else
   f = frac_of_real(p)
   p_used = f
   q = frac_div(frac(1), f)
   w = [q, frac_sub(frac(1), q)]
end if
end subroutine pow_high

!> cvxpy's pow_mid (0 < p < 1): t <= x^p 1^(1-p), weights (p, 1 - p)
recursive subroutine pow_mid(p, max_den, approx, p_used, w)
real(kind=dp), intent(in) :: p
integer, intent(in) :: max_den
logical, intent(in) :: approx
type(fraction), intent(out) :: p_used, w(2)
if (.not. (p > 0.0_dp .and. p < 1.0_dp)) &
   call raise_error(cvf_value_error, 'pow_mid: p must be in (0, 1)')
if (approx) then
   p_used = frac_limit_real(p, max_den)
else
   p_used = frac_of_real(p)
end if
w = [p_used, frac_sub(frac(1), p_used)]
end subroutine pow_mid

!> cvxpy's pow_neg (p < 0): 1 <= x^(p/(p-1)) t^(-1/(p-1)), weights (p/(p-1), -1/(p-1))
recursive subroutine pow_neg(p, max_den, approx, p_used, w)
real(kind=dp), intent(in) :: p
integer, intent(in) :: max_den
logical, intent(in) :: approx
type(fraction), intent(out) :: p_used, w(2)
type(fraction) :: q
integer(kind=i16) :: n, d
if (.not. (p < 0.0_dp)) call raise_error(cvf_value_error, 'pow_neg: p must be < 0')
call exact16(p, n, d)
if (approx) then
   q = limit16(n, n - d, max_den)           ! Fraction(p/(p-1)).limit_denominator
   p_used = frac_div(q, frac_sub(q, frac(1)))
   w = [q, frac_sub(frac(1), q)]
else
   p_used = make16(n, d)
   q = make16(n, n - d)
   w = [q, frac_sub(frac(1), q)]
end if
end subroutine pow_neg

! ================================ weights ================================================

!> cvxpy's fracify: a valid fractional weight vector w approximating a/sum(a) with
!> denominators at most max_den (rounded up to a power of 2).  If integer is .true. the
!> entries of a are integers (Python ints): w = a/sum(a) exactly.  Otherwise each a_i/sum(a)
!> is approximated by limit_denominator, or by make_frac when those do not sum to 1.
recursive function fracify(a, max_den, integer) result(w)
real(kind=dp), intent(in) :: a(:)
integer, intent(in) :: max_den
logical, intent(in) :: integer
type(fraction), allocatable :: w(:)
type(fraction), allocatable :: wd(:)
type(fraction) :: s
integer(kind=i8) :: md
real(kind=dp) :: total
integer :: i
if (any(a < 0.0_dp)) call raise_error(cvf_value_error, 'Input powers must be nonnegative.')
md = next_pow2(int(max_den, i8))
allocate (w(size(a)))
if (integer) then
   do i = 1, size(a)
      w(i) = make16(nint(a(i), i16), nint(sum(a), i16))
   end do
   if (maxval(w%den) > md) call raise_error(cvf_value_error, &
      "Can't reliably represent the input weight vector.")
else
   total = sum(a)
   s = frac(0)
   do i = 1, size(a)
      w(i) = frac_limit_real(a(i)/total, int(md))
      s = frac_add(s, w(i))
   end do
   if (.not. frac_eq(s, frac(1))) w = make_frac(a, md)
end if
wd = dyad_completion(w)
if (maxval(wd%den) > md) call raise_error(cvf_value_error, &
   "Can't reliably represent the input weight vector.")
end function fracify

!> cvxpy's make_frac: a/sum(a) approximated by fractions with denominator exactly denom
recursive function make_frac(a, denom) result(w)
real(kind=dp), intent(in) :: a(:)
integer(kind=i8), intent(in) :: denom
type(fraction), allocatable :: w(:)
real(kind=dp), allocatable :: an(:), err(:)
integer(kind=i8), allocatable :: b(:)
integer, allocatable :: idx(:)
integer :: i, j, k, nadd
an = a/sum(a)
b = int(real(denom, dp)*an, i8)
err = real(b, dp)/real(denom, dp) - an
! stable argsort of err (ascending)
idx = [(i, i=1, size(a))]
do i = 2, size(a)
   k = idx(i)
   j = i - 1
   do while (j >= 1)
      if (err(idx(j)) <= err(k)) exit
      idx(j + 1) = idx(j)
      j = j - 1
   end do
   idx(j + 1) = k
end do
nadd = int(denom - sum(b))
do i = 1, min(nadd, size(a))
   b(idx(i)) = b(idx(i)) + 1
end do
allocate (w(size(a)))
do i = 1, size(a)
   w(i) = make16(int(b(i), i16), int(denom, i16))
end do
end function make_frac

!> cvxpy's dyad_completion: w itself if all denominators are powers of 2, otherwise the
!> weights scaled by d/p (d the largest non-dyadic denominator, p = next_pow2(d)) with the
!> dummy weight (p - d)/p appended, recursively
recursive function dyad_completion(w) result(wd)
type(fraction), intent(in) :: w(:)
type(fraction), allocatable :: wd(:)
type(fraction), allocatable :: aug(:)
integer(kind=i8) :: d, p
integer :: i
d = 0
do i = 1, size(w)
   if (.not. is_power2(w(i)%den)) d = max(d, w(i)%den)
end do
if (d == 0) then
   wd = w
   return
end if
p = next_pow2(d)
allocate (aug(size(w) + 1))
do i = 1, size(w)
   aug(i) = make16(int(w(i)%num, i16)*d, int(w(i)%den, i16)*p)
end do
aug(size(w) + 1) = make16(int(p - d, i16), int(p, i16))
wd = dyad_completion(aug)
end function dyad_completion

! ================================ the gm tree ============================================

!> cvxpy's split of a dyadic weight vector (numerators over the common denominator den):
!> child1 + child2 = 2 w; no children for a unit vector
recursive subroutine split(w, den, c1, c2, leaf)
integer(kind=i8), intent(in) :: w(:), den
integer(kind=i8), intent(out) :: c1(size(w)), c2(size(w))
logical, intent(out) :: leaf
integer(kind=i8) :: bit
integer :: i
leaf = any(w == den)
c1 = 0
c2 = 0
if (leaf) return
bit = den
c2 = 2*w
do while (bit >= 1)
   do i = 1, size(w)
      if (c2(i) >= bit) then
         c2(i) = c2(i) - bit
         c1(i) = c1(i) + bit
      end if
      if (sum(c1) == den) return
   end do
   bit = bit/2
end do
call raise_error(cvf_value_error, 'split: something wrong with the dyadic weights')
end subroutine split

!> one 3-d SOC per entry: t <= sqrt(x y), as SOC(x + y, [x - y; 2 t]) (cvxpy's gm)
recursive type(constraint) function gm(t, x, y) result(c)
type(expr), intent(in) :: t, x, y
integer :: n
n = nsize(t)
c = soc(reshape(x + y, [n, 1]), vstack([reshape(x - y, [1, n]), &
   reshape(2.0_dp*t, [1, n])]), axis=0)
end function gm

!> cvxpy's powcone_constrs: PowCone3D(x_1, x_2, t, alpha)
recursive function powcone_constrs(t, x_list, alpha) result(cons)
type(expr), intent(in) :: t, x_list(:)
real(kind=dp), intent(in) :: alpha
type(constraint), allocatable :: cons(:)
cons = [powcone3d(x_list(1), x_list(2), t, alpha)]
end function powcone_constrs

!> cvxpy's gm_constrs: constraints for t <= x_1^p_1 ... x_n^p_n (elementwise), p a weight
!> vector of fractions summing to 1.  The dyadic completion of p adds dummy entries equal to
!> t; every internal node of the decomposition tree other than the root and the leaves gets
!> a new variable of the shape of t.
recursive function gm_constrs(t, x_list, p) result(cons)
type(expr), intent(in) :: t, x_list(:)
type(fraction), intent(in) :: p(:)
type(constraint), allocatable :: cons(:)
type(fraction), allocatable :: w(:)
type(fraction) :: s
integer(kind=i8), allocatable :: keys(:, :), kids(:, :)
integer(kind=i8) :: den
integer(kind=i8), allocatable :: c1(:), c2(:)
logical, allocatable :: leaf(:)
type(expr), allocatable :: xs(:), dv(:)
logical, allocatable :: has_dv(:)
integer :: n, nk, it, i, j, a, b, c, nc
logical :: lf
s = frac(0)
do i = 1, size(p)
   if (p(i)%num < 0) call raise_error(cvf_value_error, 'gm_constrs: negative weight')
   s = frac_add(s, p(i))
end do
if (.not. frac_eq(s, frac(1))) call raise_error(cvf_value_error, &
   'gm_constrs: the weights must sum to 1')
w = dyad_completion(p)
n = size(w)
den = maxval(w%den)
! x_list completed with t for the dummy weights
allocate (xs(n))
xs(1:size(x_list)) = x_list
do i = size(x_list) + 1, n
   xs(i) = t
end do
! decompose: keys in breadth-first order of discovery, kids(:, k) = indices of the children
allocate (keys(n, 16), kids(2, 16), leaf(16), c1(n), c2(n))
nk = 1
keys(:, 1) = w%num*(den/w%den)
it = 0
do while (it < nk)
   it = it + 1
   call split(keys(:, it), den, c1, c2, lf)
   leaf(it) = lf
   kids(:, it) = 0
   if (lf) cycle
   kids(1, it) = find_or_add(c1)
   kids(2, it) = find_or_add(c2)
end do
! the expression of each node: t for the root, x_i for the unit vectors, new variables
allocate (dv(nk), has_dv(nk))
has_dv = .false.
dv(1) = t
has_dv(1) = .true.
do i = 1, n
   if (w(i)%num > 0) then
      do j = 1, nk
         if (keys(i, j) == den) then
            dv(j) = xs(i)
            has_dv(j) = .true.
         end if
      end do
   end if
end do
allocate (cons(count(.not. leaf(1:nk))))
nc = 0
do j = 1, nk
   if (leaf(j)) cycle
   a = j
   b = kids(1, j)
   c = kids(2, j)
   call node_expr(a)
   call node_expr(b)
   call node_expr(c)
   nc = nc + 1
   cons(nc) = gm(dv(a), dv(b), dv(c))
end do
if (size(x_list) == 1) cons = [cons, t == x_list(1)]

contains

   recursive integer function find_or_add(v) result(k)
   integer(kind=i8), intent(in) :: v(:)
   integer(kind=i8), allocatable :: tk(:, :), tkid(:, :)
   logical, allocatable :: tl(:)
   do k = 1, nk
      if (all(keys(:, k) == v)) return
   end do
   if (nk == size(keys, 2)) then
      allocate (tk(n, 2*nk), tkid(2, 2*nk), tl(2*nk))
      tk(:, 1:nk) = keys(:, 1:nk)
      tkid(:, 1:nk) = kids(:, 1:nk)
      tl(1:nk) = leaf(1:nk)
      call move_alloc(tk, keys)
      call move_alloc(tkid, kids)
      call move_alloc(tl, leaf)
   end if
   nk = nk + 1
   keys(:, nk) = v
   k = nk
   end function find_or_add

   recursive subroutine node_expr(k)
   integer, intent(in) :: k
   if (has_dv(k)) return
   dv(k) = variable(nrows(t), ncols(t))
   has_dv(k) = .true.
   end subroutine node_expr

end function gm_constrs

end module cvf_power_tools
