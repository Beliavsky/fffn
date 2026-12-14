!> Portfolio weights and clustering of assets: a translation of the weight
!> functions of ffn.core (ffn, Copyright (c) 2015 Philippe Morissette, MIT
!> license): inverse-volatility, mean-variance (maximum Sharpe ratio) and equal
!> risk contribution weights, weight limits, random weights and the fast threshold
!> clustering algorithm (FTCA).
!>
!> Returns are matrices returns(T, n) (dates by assets) without missing values.
!> The Ledoit-Wolf covariance is that of scikit-learn (as copied from fPortfolioOpt,
!> MIT); SLSQP is the modern Fortran version of jacobwilliams/slsqp (BSD-3-Clause).
module fffn_weights
use fffn_kinds, only: dp, nan, is_nan, is_finite
use fffn_linalg, only: sym_eig
use fffn_series, only: ffn_error
use slsqp_module, only: slsqp_solver
implicit none
private
public :: calc_inv_vol_weights, calc_mean_var_weights, calc_erc_weights, ledoit_wolf, &
   standard_covariance, limit_weights, random_weights, calc_ftca, int_list, correlation_matrix, &
   column_std

!> a list of integers (the members of a cluster)
type :: int_list
   integer, allocatable :: items(:)
end type int_list

!> SLSQP with the data of the objective
type, extends(slsqp_solver) :: weight_solver
   real(kind=dp), allocatable :: mu(:), cov(:, :), b(:)
   real(kind=dp) :: rf = 0.0_dp
   integer :: kind = 1 !< 1 mean-variance, 2 risk parity
end type weight_solver

contains

!> standard deviations (ddof 1) of the columns
function column_std(r) result(s)
real(kind=dp), intent(in) :: r(:, :)
real(kind=dp) :: s(size(r, 2))
integer :: j, t
real(kind=dp) :: m
t = size(r, 1)
do j = 1, size(r, 2)
   m = sum(r(:, j))/t
   s(j) = sqrt(sum((r(:, j) - m)**2)/(t - 1))
end do
end function column_std

!> weights proportional to 1/volatility (NaN for constant columns), summing to one
function calc_inv_vol_weights(returns) result(w)
real(kind=dp), intent(in) :: returns(:, :)
real(kind=dp) :: w(size(returns, 2))
integer :: j
w = 1.0_dp/column_std(returns)
do j = 1, size(w)
   if (maxval(returns(:, j)) == minval(returns(:, j)) .or. .not. is_finite(w(j))) w(j) = nan()
end do
w = w/sum(w, mask=.not. is_nan(w))
end function calc_inv_vol_weights

!> sample covariance (ddof 1), checked to be positive semidefinite
function standard_covariance(r) result(c)
real(kind=dp), intent(in) :: r(:, :)
real(kind=dp) :: c(size(r, 2), size(r, 2))
real(kind=dp) :: x(size(r, 1), size(r, 2)), ev(size(r, 2)), v(size(r, 2), size(r, 2)), scale, tol
integer :: j, t
t = size(r, 1)
do j = 1, size(r, 2)
   x(:, j) = r(:, j) - sum(r(:, j))/t
end do
c = matmul(transpose(x), x)/(t - 1)
scale = maxval(abs(c))
if (scale == 0.0_dp) return
call sym_eig(c/scale, ev, v)
tol = epsilon(1.0_dp)*size(ev)*maxval(abs(ev))
if (minval(ev) < -tol) call ffn_error('standard covariance matrix must be positive semidefinite')
end function standard_covariance

!> Ledoit-Wolf shrunk covariance (sklearn.covariance.ledoit_wolf: centred data,
!> shrinkage towards a multiple of the identity)
function ledoit_wolf(r, shrinkage) result(c)
real(kind=dp), intent(in) :: r(:, :)
real(kind=dp), intent(out), optional :: shrinkage
real(kind=dp) :: c(size(r, 2), size(r, 2))
real(kind=dp), allocatable :: x(:, :), x2(:, :), emp_cov_trace(:)
real(kind=dp) :: mu, beta_, delta_, beta, d, delta
integer :: t, n, j
t = size(r, 1)
n = size(r, 2)
x = r
do j = 1, n
   x(:, j) = x(:, j) - sum(x(:, j))/t
end do
if (n == 1) then
   c = sum(x**2)/t
   if (present(shrinkage)) shrinkage = 0.0_dp
   return
end if
x2 = x**2
emp_cov_trace = sum(x2, dim=1)/t
mu = sum(emp_cov_trace)/n
beta_ = sum(matmul(transpose(x2), x2))
delta_ = sum(matmul(transpose(x), x)**2)/real(t, dp)**2
beta = 1.0_dp/(real(n, dp)*t)*(beta_/t - delta_)
d = (delta_ - 2.0_dp*mu*sum(emp_cov_trace) + n*mu**2)/n
beta = min(beta, d)
if (beta == 0.0_dp) then
   delta = 0.0_dp
else
   delta = beta/d
end if
c = matmul(transpose(x), x)/t
mu = 0.0_dp
do j = 1, n
   mu = mu + c(j, j)
end do
mu = mu/n
c = (1.0_dp - delta)*c
do j = 1, n
   c(j, j) = c(j, j) + delta*mu
end do
if (present(shrinkage)) shrinkage = delta
end function ledoit_wolf

!> the covariance by covar_method: 'ledoit-wolf' (default) or 'standard'
function covariance(r, covar_method) result(c)
real(kind=dp), intent(in) :: r(:, :)
character(len=*), intent(in), optional :: covar_method
real(kind=dp) :: c(size(r, 2), size(r, 2))
character(len=:), allocatable :: m
m = 'ledoit-wolf'
if (present(covar_method)) m = covar_method
select case (m)
case ('ledoit-wolf'); c = ledoit_wolf(r)
case ('standard'); c = standard_covariance(r)
case default; call ffn_error('covar_method not implemented')
end select
end function covariance

!> mean-variance weights maximizing the Sharpe ratio (mean - rf)/vol of the
!> returns, within weight bounds (0, 1 by default) and summing to one
function calc_mean_var_weights(returns, lower, upper, rf, covar_method) result(w)
real(kind=dp), intent(in) :: returns(:, :)
real(kind=dp), intent(in), optional :: lower, upper, rf
character(len=*), intent(in), optional :: covar_method
real(kind=dp) :: w(size(returns, 2))
type(weight_solver) :: s
real(kind=dp), allocatable :: xl(:), xu(:), mu(:), cov(:, :)
integer :: n, istat, j
logical :: ok
n = size(returns, 2)
allocate (xl(n), xu(n))
xl = 0.0_dp
xu = 1.0_dp
if (present(lower)) xl = lower
if (present(upper)) xu = upper
mu = [(sum(returns(:, j))/size(returns, 1), j=1, n)]
cov = covariance(returns, covar_method)
call s%initialize(n=n, m=1, meq=1, max_iter=1000, acc=1.0e-14_dp, f=objective, g=gradient, &
   xl=xl, xu=xu, status_ok=ok, iprint=0)
if (.not. ok) call ffn_error('SLSQP initialisation failed')
s%mu = mu
s%cov = cov
s%kind = 1
s%rf = 0.0_dp
if (present(rf)) s%rf = rf
w = 1.0_dp/n
call s%optimize(w, istat)
if (istat /= 0 .and. istat /= 9) call ffn_error('mean-variance optimization failed')
end function calc_mean_var_weights

subroutine objective(me, x, f, c)
class(slsqp_solver), intent(inout) :: me
real(kind=dp), dimension(:), intent(in) :: x
real(kind=dp), intent(out) :: f
real(kind=dp), dimension(:), intent(out) :: c
real(kind=dp), allocatable :: trc(:)
select type (me)
class is (weight_solver)
   if (me%kind == 1) then
      f = -(dot_product(me%mu, x) - me%rf)/sqrt(dot_product(x, matmul(me%cov, x)))
   else
      trc = x*matmul(me%cov, x)
      f = sum(abs(trc - me%b*sum(trc)))
   end if
end select
c(1) = sum(x) - 1.0_dp
end subroutine objective

subroutine gradient(me, x, g, a)
class(slsqp_solver), intent(inout) :: me
real(kind=dp), dimension(:), intent(in) :: x
real(kind=dp), dimension(:), intent(out) :: g
real(kind=dp), dimension(:, :), intent(out) :: a
real(kind=dp) :: sig, ret, h, fp, fm, cc(1)
real(kind=dp), allocatable :: xx(:)
integer :: i
select type (me)
class is (weight_solver)
   if (me%kind == 1) then
      sig = sqrt(dot_product(x, matmul(me%cov, x)))
      ret = dot_product(me%mu, x) - me%rf
      g = -(me%mu/sig - ret*matmul(me%cov, x)/sig**3)
   else
      xx = x
      do i = 1, size(x)
         h = 1.0e-8_dp*max(1.0_dp, abs(x(i)))
         xx(i) = x(i) + h
         call objective(me, xx, fp, cc)
         xx(i) = x(i) - h
         call objective(me, xx, fm, cc)
         xx(i) = x(i)
         g(i) = (fp - fm)/(2.0_dp*h)
      end do
   end if
end select
a = 1.0_dp
end subroutine gradient

!> equal risk contribution (risk parity) weights, with optional risk budgets
!> risk_weights; risk_parity_method 'ccd' (cyclical coordinate descent, default)
!> or 'slsqp'
function calc_erc_weights(returns, initial_weights, risk_weights, covar_method, &
   risk_parity_method, maximum_iterations, tolerance) result(w)
real(kind=dp), intent(in) :: returns(:, :)
real(kind=dp), intent(in), optional :: initial_weights(:), risk_weights(:), tolerance
character(len=*), intent(in), optional :: covar_method, risk_parity_method
integer, intent(in), optional :: maximum_iterations
real(kind=dp) :: w(size(returns, 2))
real(kind=dp), allocatable :: cov(:, :), b(:), x0(:), inv_vol(:)
character(len=:), allocatable :: method
integer :: n, maxit, i
real(kind=dp) :: tol
n = size(returns, 2)
allocate (b(n))
b = 1.0_dp
if (present(risk_weights)) then
   if (size(risk_weights) /= n) call ffn_error('risk_weights must have one value per return column')
   if (any(.not. is_finite(risk_weights)) .or. any(risk_weights < 0.0_dp) .or. &
      .not. any(risk_weights > 0.0_dp)) &
      call ffn_error('risk_weights must be finite and nonnegative with a positive total')
   b = risk_weights
end if
b = b/maxval(b)
b = b/sum(b)
cov = covariance(returns, covar_method)
if (present(initial_weights)) then
   x0 = initial_weights
else
   inv_vol = [(1.0_dp/sqrt(cov(i, i)), i=1, n)]
   x0 = inv_vol/sum(inv_vol)
end if
maxit = 100
if (present(maximum_iterations)) maxit = maximum_iterations
tol = 1.0e-8_dp
if (present(tolerance)) tol = tolerance
method = 'ccd'
if (present(risk_parity_method)) method = risk_parity_method
select case (method)
case ('ccd')
   w = erc_ccd(x0, cov, b, maxit, tol)
case ('slsqp')
   w = erc_slsqp(x0, cov, b, maxit, tol)
case default
   call ffn_error('risk_parity_method not implemented')
end select
end function calc_erc_weights

function erc_ccd(x0_in, cov, b, maxit, tol) result(w)
real(kind=dp), intent(in) :: x0_in(:), cov(:, :), b(:), tol
integer, intent(in) :: maxit
real(kind=dp) :: w(size(x0_in))
real(kind=dp), allocatable :: x(:), x0(:), var(:), ctr(:)
real(kind=dp) :: sigma_x, alpha, beta, gamma, x_tilde, x_i
integer :: n, it, i
character(len=20) :: buf
n = size(x0_in)
x0 = x0_in
x = x0
var = [(cov(i, i), i=1, n)]
ctr = matmul(cov, x)
sigma_x = sqrt(dot_product(x, ctr))
do it = 1, maxit
   do i = 1, n
      alpha = var(i)
      beta = ctr(i) - x(i)*alpha
      gamma = -b(i)*sigma_x
      x_tilde = (-beta + sqrt(beta*beta - 4.0_dp*alpha*gamma))/(2.0_dp*alpha)
      x_i = x(i)
      ctr = ctr - cov(i, :)*x_i + cov(i, :)*x_tilde
      sigma_x = sigma_x*sigma_x - 2.0_dp*x_i*dot_product(cov(i, :), x) + x_i*x_i*var(i)
      x(i) = x_tilde
      sigma_x = sqrt(sigma_x + 2.0_dp*x_tilde*dot_product(cov(i, :), x) - x_tilde*x_tilde*var(i))
   end do
   if (sum(((x - x0)/sum(x))**2) < tol) then
      w = x/sum(x)
      return
   end if
   x0 = x
end do
write (buf, '(i0)') maxit
call ffn_error('No solution found after '//trim(buf)//' iterations.')
end function erc_ccd

function erc_slsqp(x0, cov_in, b, maxit, tol) result(w)
real(kind=dp), intent(in) :: x0(:), cov_in(:, :), b(:), tol
integer, intent(in) :: maxit
real(kind=dp) :: w(size(x0))
type(weight_solver) :: s
real(kind=dp), allocatable :: cov(:, :), xl(:), xu(:)
real(kind=dp) :: scale
integer :: n, istat, i
logical :: ok
n = size(x0)
cov = cov_in
scale = sum([(cov(i, i), i=1, n)])/n
if (is_finite(scale) .and. scale > 0.0_dp) cov = cov/scale
allocate (xl(n), xu(n))
xl = 0.0_dp
xu = huge(1.0_dp)
call s%initialize(n=n, m=1, meq=1, max_iter=maxit, acc=tol, f=objective, g=gradient, &
   xl=xl, xu=xu, status_ok=ok, iprint=0)
if (.not. ok) call ffn_error('SLSQP initialisation failed')
s%cov = cov
s%b = b
s%kind = 2
w = x0
call s%optimize(w, istat)
if (istat /= 0 .and. istat /= 9) call ffn_error('risk parity optimization failed')
end function erc_slsqp

!> cap the weights (summing to one) at limit, giving the excess to the others in
!> proportion to their weights, until none exceeds it
recursive function limit_weights(weights, limit) result(res)
real(kind=dp), intent(in) :: weights(:)
real(kind=dp), intent(in), optional :: limit
real(kind=dp) :: res(size(weights))
real(kind=dp) :: lim, to_rebalance, ok_sum
logical :: over(size(weights)), under(size(weights))
integer :: n_ok
lim = 0.1_dp
if (present(limit)) lim = limit
if (size(weights) == 0 .or. lim < 1.0_dp/size(weights)) &
   call ffn_error('invalid limit -> 1 / limit must be <= len(weights)')
if (any(.not. is_finite(weights))) call ffn_error('weights must contain only finite values')
if (abs(sum(weights) - 1.0_dp) > 1.0e-5_dp*1.0_dp + 1.0e-8_dp) &
   call ffn_error('Expecting weights (that sum to 1)')
res = weights
if (.not. any(res > lim) .and. any(res < 0.0_dp)) return
over = res > lim
under = res < lim
to_rebalance = sum(res - lim, mask=over)
n_ok = count(under)
ok_sum = sum(res, mask=under)
if (n_ok > 0 .and. all(pack(res, under) == 0.0_dp)) then
   where (under) res = res + to_rebalance/n_ok
else
   where (under) res = res + (res/ok_sum)*to_rebalance
end if
where (over) res = lim
if (any(res > lim)) res = limit_weights(res, lim)
end function limit_weights

!> n random weights within bounds (0, 1 by default) summing to total (1 by
!> default), drawn sequentially and shuffled (ffn random_weights)
function random_weights(n, lower, upper, total) result(w)
integer, intent(in) :: n
real(kind=dp), intent(in), optional :: lower, upper, total
real(kind=dp) :: w(n)
real(kind=dp) :: low, high, tot, tgt, rhigh, rlow, lowb, highb, u, tmp
integer :: i, rn, j
low = 0.0_dp
high = 1.0_dp
tot = 1.0_dp
if (present(lower)) low = lower
if (present(upper)) high = upper
if (present(total)) tot = total
if (high < low) call ffn_error('Higher bound must be greater or equal to lower bound')
if (n*high < tot .or. n*low > tot) call ffn_error('solution not possible with given n and bounds')
tgt = -tot
do i = 1, n
   rn = n - i
   rhigh = rn*high
   rlow = rn*low
   lowb = max(-rhigh - tgt, low)
   highb = min(-rlow - tgt, high)
   call random_number(u)
   w(i) = lowb + (highb - lowb)*u
   tgt = tgt + w(i)
end do
do i = n, 2, -1 ! Fisher-Yates shuffle
   call random_number(u)
   j = 1 + int(u*i)
   tmp = w(i); w(i) = w(j); w(j) = tmp
end do
end function random_weights

!> correlation matrix of the columns
function correlation_matrix(r) result(c)
real(kind=dp), intent(in) :: r(:, :)
real(kind=dp) :: c(size(r, 2), size(r, 2))
real(kind=dp) :: x(size(r, 1), size(r, 2)), s(size(r, 2))
integer :: j, t
t = size(r, 1)
do j = 1, size(r, 2)
   x(:, j) = r(:, j) - sum(r(:, j))/t
   s(j) = sqrt(sum(x(:, j)**2))
end do
c = matmul(transpose(x), x)
do j = 1, size(r, 2)
   c(:, j) = c(:, j)/(s*s(j))
   c(j, j) = 1.0_dp
end do
end function correlation_matrix

!> fast threshold clustering (David Varadi): clusters of the assets whose
!> correlations exceed threshold (0.5 by default); clusters(k)%items are column
!> numbers
function calc_ftca(returns, threshold) result(clusters)
real(kind=dp), intent(in) :: returns(:, :)
real(kind=dp), intent(in), optional :: threshold
type(int_list), allocatable :: clusters(:)
real(kind=dp), allocatable :: c(:, :), means(:)
integer, allocatable :: remain(:), order(:), members(:)
logical, allocatable :: sel(:)
real(kind=dp) :: th
integer :: low, high, i, s, seed
th = 0.5_dp
if (present(threshold)) th = threshold
c = correlation_matrix(returns)
remain = [(i, i=1, size(returns, 2))]
allocate (clusters(0))
do while (size(remain) > 0)
   if (size(remain) == 1) then
      clusters = [clusters, int_list([remain(1)])]
      exit
   end if
   means = [(sum(c(remain, remain(i)))/size(remain), i=1, size(remain))]
   order = sort_index(means)
   low = remain(order(1))
   high = remain(order(size(order)))
   remain = pack(remain, remain /= low .and. remain /= high)
   if (c(low, high) > th) then
      sel = (c(remain, high) + c(remain, low))/2.0_dp > th
      members = [low, high, pack(remain, sel)]
      clusters = [clusters, int_list(members)]
      remain = pack(remain, .not. sel)
   else
      do s = 1, 2
         if (s == 1) then
            seed = high
         else
            seed = low
         end if
         sel = c(remain, seed) > th
         members = [seed, pack(remain, sel)]
         clusters = [clusters, int_list(members)]
         remain = pack(remain, .not. sel)
      end do
   end if
end do
end function calc_ftca

!> indices that sort v ascending (stable)
function sort_index(v) result(idx)
real(kind=dp), intent(in) :: v(:)
integer :: idx(size(v))
integer :: i, j, k
idx = [(i, i=1, size(v))]
do i = 2, size(v)
   k = idx(i)
   j = i - 1
   do while (j >= 1)
      if (v(idx(j)) <= v(k)) exit
      idx(j + 1) = idx(j)
      j = j - 1
   end do
   idx(j + 1) = k
end do
end function sort_index

end module fffn_weights
