!> Backtest overfitting statistics and the bootstrap: a translation of
!> calc_expected_max_sharpe, calc_deflated_sharpe_ratio,
!> calc_prob_backtest_overfitting and resample_returns of ffn.core (ffn, Copyright
!> (c) 2015 Philippe Morissette, MIT license).
!>
!> The bootstrap draws its samples with the Mersenne Twister and the bounded
!> integers of numpy's legacy RandomState, so a seed gives the samples of ffn.
module fffn_overfit
use fffn_kinds, only: dp, nan, is_nan, is_finite
use fffn_dist, only: norm_cdf, norm_ppf
use fffn_series
use fffn_core, only: calc_sharpe, to_excess_returns, infer_nperiods, nan_mean, nan_std, &
   nan_skew, nan_kurt
implicit none
private
public :: calc_expected_max_sharpe, calc_deflated_sharpe_ratio, calc_prob_backtest_overfitting, &
   resample_returns, mt19937, pbo_result

integer, parameter :: i8 = selected_int_kind(18)

!> the 32-bit Mersenne Twister (MT19937) of numpy's RandomState
type :: mt19937
   integer(i8) :: mt(0:623)
   integer :: mti = 625
contains
   procedure :: seed => mt_seed
   procedure :: next_uint32 => mt_next
   procedure :: randint => mt_randint
end type mt19937

!> probability of backtest overfitting with the logits of the combinations
type :: pbo_result
   real(kind=dp) :: pbo
   real(kind=dp), allocatable :: logits(:)
   real(kind=dp) :: mean_oos_rank
end type pbo_result

abstract interface
   function sample_function(x) result(v)
      import :: tseries, dp
      type(tseries), intent(in) :: x
      real(kind=dp) :: v
   end function sample_function
end interface

contains

!> expected maximum Sharpe ratio of n_trials trials with Sharpe ratios of
!> standard deviation sr_std (Bailey and Lopez de Prado)
real(kind=dp) function calc_expected_max_sharpe(n_trials, sr_std) result(e)
integer, intent(in) :: n_trials
real(kind=dp), intent(in) :: sr_std
real(kind=dp), parameter :: euler_gamma = 0.57721566490153286060651209_dp
if (n_trials < 1) call ffn_error('n_trials must be at least 1')
if (n_trials == 1 .or. .not. sr_std > 0.0_dp) then
   e = 0.0_dp
   return
end if
e = sr_std*((1.0_dp - euler_gamma)*norm_ppf(1.0_dp - 1.0_dp/n_trials) + &
   euler_gamma*norm_ppf(1.0_dp - 1.0_dp/(n_trials*exp(1.0_dp))))
end function calc_expected_max_sharpe

!> deflated Sharpe ratio: the probability that the Sharpe ratio of returns exceeds
!> the expected maximum of the trial Sharpe ratios (annualized unless
!> annualized_trials is .false.), given the skewness and kurtosis of the returns
real(kind=dp) function calc_deflated_sharpe_ratio(returns, trial_sharpe_ratios, rf, nperiods, &
   annualized_trials) result(p)
type(tseries), intent(in) :: returns
real(kind=dp), intent(in) :: trial_sharpe_ratios(:)
real(kind=dp), intent(in), optional :: rf, nperiods
logical, intent(in), optional :: annualized_trials
type(tseries) :: er
real(kind=dp), allocatable :: trials(:)
real(kind=dp) :: npd, sr, spread, scale, sr0, sk, ku, var_adj
logical :: ann
integer :: n
ann = .true.
if (present(annualized_trials)) ann = annualized_trials
if (present(nperiods)) then
   npd = nperiods
else
   npd = infer_nperiods(returns%dates)
end if
if (ann .and. .not. is_nan(npd)) then
   if (.not. is_finite(npd) .or. npd <= 0.0_dp) call ffn_error('nperiods must be finite and '// &
      'positive for annualized trial Sharpe ratios.')
end if
sr = calc_sharpe(returns, rf, npd, annualize_=.false.)
if (ann .and. is_nan(npd)) call ffn_error('Cannot infer return frequency to deannualize trial '// &
   'Sharpe ratios.')
if (any(.not. is_finite(trial_sharpe_ratios))) then
   p = nan()
   return
end if
trials = trial_sharpe_ratios
if (ann) trials = trials/sqrt(npd)
er = to_excess_returns(returns, rf, npd)
n = count(.not. is_nan(er%values))
if (n < 3 .or. is_nan(sr)) then
   p = nan()
   return
end if
spread = maxval(er%values, mask=.not. is_nan(er%values)) - minval(er%values, mask=.not. is_nan(er%values))
scale = max(maxval(abs(returns%values), mask=.not. is_nan(returns%values)), &
   maxval(abs(er%values), mask=.not. is_nan(er%values)))
if (.not. spread > 4.0_dp*epsilon(1.0_dp)*scale) then
   p = nan()
   return
end if
sr0 = calc_expected_max_sharpe(size(trials), nan_std(trials))
sk = nan_skew(er%values)
ku = nan_kurt(er%values) + 3.0_dp
var_adj = 1.0_dp - sk*sr + (ku - 1.0_dp)/4.0_dp*sr**2
if (.not. var_adj > 0.0_dp) then
   p = nan()
   return
end if
p = norm_cdf((sr - sr0)*sqrt(real(n - 1, dp))/sqrt(var_adj))
end function calc_deflated_sharpe_ratio

!> Sharpe ratios (mean over standard deviation) of the columns; NaN for columns
!> without dispersion
function column_sharpe(r) result(s)
real(kind=dp), intent(in) :: r(:, :)
real(kind=dp) :: s(size(r, 2))
integer :: j
real(kind=dp) :: sd
do j = 1, size(r, 2)
   sd = nan_std(r(:, j))
   if (sd > 0.0_dp .and. maxval(r(:, j)) > minval(r(:, j))) then
      s(j) = nan_mean(r(:, j))/sd
   else
      s(j) = nan()
   end if
end do
end function column_sharpe

!> probability of backtest overfitting by combinatorially symmetric cross
!> validation (Bailey et al.): the returns (T, trials) are split into n_blocks
!> blocks (16 by default); for each half of the blocks as the in-sample set, the
!> best trial in sample is ranked out of sample by Sharpe ratio
function calc_prob_backtest_overfitting(trial_returns, n_blocks) result(res)
real(kind=dp), intent(in) :: trial_returns(:, :)
integer, intent(in), optional :: n_blocks
type(pbo_result) :: res
integer :: nb, nobs, ntr, rows, bsize, ncomb, fold, half, i, winner, pos, k, d
integer, allocatable :: comb(:), in_rows(:), out_rows(:)
logical, allocatable :: chosen(:)
real(kind=dp), allocatable :: is_perf(:), oos_perf(:), ranks(:), train(:), test(:)
real(kind=dp) :: score, rank, omega
logical :: ok
nb = 16
if (present(n_blocks)) nb = n_blocks
if (nb < 2 .or. mod(nb, 2) /= 0) call ffn_error('n_blocks must be an even integer and at least 2')
nobs = size(trial_returns, 1)
ntr = size(trial_returns, 2)
rows = (nobs/nb)*nb
if (rows < nb .or. ntr < 2) call ffn_error('not enough observations or trials for the requested blocks')
bsize = rows/nb
half = nb/2
ncomb = nint(binomial(nb, half))
allocate (res%logits(ncomb), ranks(ncomb), chosen(nb))
res%logits = nan()
ranks = nan()
comb = [(i, i=1, half)]
ok = .true.
do fold = 0, ncomb/2 - 1
   chosen = .false.
   chosen(comb) = .true.
   in_rows = block_rows(chosen)
   out_rows = block_rows(.not. chosen)
   is_perf = column_sharpe(trial_returns(in_rows, :))
   oos_perf = column_sharpe(trial_returns(out_rows, :))
   if (all(is_finite(is_perf)) .and. all(is_finite(oos_perf))) then
      do d = 1, 2
         if (d == 1) then
            pos = fold + 1
            train = is_perf
            test = oos_perf
         else
            pos = ncomb - fold
            train = oos_perf
            test = is_perf
         end if
         winner = maxloc(train, dim=1)
         score = test(winner)
         rank = count(test < score) + (count(test == score) + 1.0_dp)/2.0_dp
         omega = rank/(ntr + 1.0_dp)
         res%logits(pos) = log(omega/(1.0_dp - omega))
         ranks(pos) = omega
      end do
   end if
   call next_combination(comb, nb)
end do
if (any(is_nan(res%logits))) then
   res%pbo = nan()
else
   res%pbo = real(count(res%logits <= 0.0_dp), dp)/ncomb
end if
res%mean_oos_rank = sum(ranks)/ncomb
contains
function block_rows(mask) result(rr)
logical, intent(in) :: mask(:)
integer, allocatable :: rr(:)
integer :: b, j
allocate (rr(0))
do b = 1, nb
   if (mask(b)) rr = [rr, [((b - 1)*bsize + j, j=1, bsize)]]
end do
end function block_rows
end function calc_prob_backtest_overfitting

real(kind=dp) function binomial(n, k) result(c)
integer, intent(in) :: n, k
integer :: i
c = 1.0_dp
do i = 1, k
   c = c*(n - k + i)/i
end do
end function binomial

!> the next k-combination of 1..n in lexicographic order (itertools.combinations)
subroutine next_combination(c, n)
integer, intent(inout) :: c(:)
integer, intent(in) :: n
integer :: k, i, j
k = size(c)
i = k
do while (i >= 1)
   if (c(i) < n - k + i) exit
   i = i - 1
end do
if (i < 1) return
c(i) = c(i) + 1
do j = i + 1, k
   c(j) = c(j - 1) + 1
end do
end subroutine next_combination

!-----------------------------------------------------------------------------
! Mersenne Twister (numpy legacy RandomState)
!-----------------------------------------------------------------------------

subroutine mt_seed(self, seed)
class(mt19937), intent(inout) :: self
integer(i8), intent(in) :: seed
integer :: i
integer(i8), parameter :: mask32 = 4294967295_i8
self%mt(0) = iand(seed, mask32)
do i = 1, 623
   self%mt(i) = iand(1812433253_i8*ieor(self%mt(i - 1), shiftr(self%mt(i - 1), 30)) + i, mask32)
end do
self%mti = 624
end subroutine mt_seed

function mt_next(self) result(y)
class(mt19937), intent(inout) :: self
integer(i8) :: y
integer(i8), parameter :: mask32 = 4294967295_i8, upper = 2147483648_i8, lower = 2147483647_i8, &
   matrix_a = 2567483615_i8
integer :: k
if (self%mti >= 624) then
   do k = 0, 623
      y = ior(iand(self%mt(k), upper), iand(self%mt(mod(k + 1, 624)), lower))
      self%mt(k) = ieor(self%mt(mod(k + 397, 624)), shiftr(y, 1))
      if (iand(y, 1_i8) /= 0) self%mt(k) = ieor(self%mt(k), matrix_a)
   end do
   self%mti = 0
end if
y = self%mt(self%mti)
self%mti = self%mti + 1
y = ieor(y, shiftr(y, 11))
y = ieor(y, iand(shiftl(y, 7), 2636928640_i8))
y = ieor(y, iand(shiftl(y, 15), 4022730752_i8))
y = ieor(y, shiftr(y, 18))
y = iand(y, mask32)
end function mt_next

!> an integer in [0, n) as numpy RandomState.randint(0, n): masked rejection
integer function mt_randint(self, n) result(v)
class(mt19937), intent(inout) :: self
integer, intent(in) :: n
integer(i8) :: rng, mask, x
rng = n - 1
if (rng == 0) then
   v = 0
   return
end if
mask = rng
mask = ior(mask, shiftr(mask, 1))
mask = ior(mask, shiftr(mask, 2))
mask = ior(mask, shiftr(mask, 4))
mask = ior(mask, shiftr(mask, 8))
mask = ior(mask, shiftr(mask, 16))
do
   x = iand(self%next_uint32(), mask)
   if (x <= rng) exit
end do
v = int(x)
end function mt_randint

!> func of num_trials bootstrap samples of the returns (drawn with replacement,
!> trial i with seed seed + i, as ffn resample_returns)
function resample_returns(returns, func, seed, num_trials) result(stats)
type(tseries), intent(in) :: returns
procedure(sample_function) :: func
integer, intent(in), optional :: seed, num_trials
real(kind=dp), allocatable :: stats(:)
type(mt19937) :: g
type(tseries) :: sample
integer :: s, nt, i, k, n
integer, allocatable :: pos(:)
s = 0
if (present(seed)) s = seed
nt = 100
if (present(num_trials)) nt = num_trials
n = n_obs(returns)
allocate (stats(nt), pos(n))
do i = 0, nt - 1
   call g%seed(int(s + i, i8))
   do k = 1, n
      pos(k) = g%randint(n) + 1
   end do
   sample%dates = returns%dates(pos)
   sample%values = returns%values(pos)
   stats(i + 1) = func(sample)
end do
end function resample_returns

end module fffn_overfit
