!> Financial functions of price and return series: a translation of the functions
!> of ffn.core (ffn, Copyright (c) 2015 Philippe Morissette, MIT license):
!> returns, price indexes, drawdowns, CAGR, Sharpe / Sortino / Calmar /
!> information ratios, ulcer and pain indexes, annualization and the inference of
!> the frequency of the data.
module fffn_core
use fffn_kinds, only: nan, is_nan, is_finite, pos_inf
use fffn_dates, only: date_to_ymd, ymd_to_date, add_months, weekday, days_in_month, &
   infer_freq_ => infer_freq, date_range, searchsorted_right, searchsorted_left
use fffn_dist, only: t_cdf, skew, kurtosis
use fffn_series
implicit none
private
public :: to_returns, to_log_returns, to_price_index, rebase, to_drawdown_series, &
   calc_max_drawdown, drawdown_details, drawdown_episodes, calc_cagr, calc_total_return, year_frac, &
   annualize, deannualize, infer_freq, infer_nperiods, to_excess_returns, calc_sharpe, &
   calc_sortino_ratio, calc_calmar_ratio, calc_risk_return_ratio, calc_information_ratio, &
   calc_prob_mom, to_ulcer_index, to_ulcer_performance_index, to_pain_index, to_pain_ratio, &
   asfreq_actual, to_monthly, winsorize, rescale, rollapply, get_num_days_required, &
   sharpe_of, sortino_of, nan_mean, nan_std, nan_skew, nan_kurt, period_end_date, &
   resample_last, previous_date

integer, parameter, public :: trading_days_per_year = 252

!> drawdown episodes: start and end dates, length in days, minimum drawdown
type, public :: drawdown_episodes
   integer, allocatable :: start(:), end(:), length(:)
   real(kind=dp), allocatable :: drawdown(:)
end type drawdown_episodes

abstract interface
   function series_function(x) result(v)
      import :: tseries, dp
      type(tseries), intent(in) :: x
      real(kind=dp) :: v
   end function series_function
end interface

contains

!-----------------------------------------------------------------------------
! moments of the non-NaN values (pandas skips NaN)
!-----------------------------------------------------------------------------

pure real(kind=dp) function nan_mean(v) result(m)
real(kind=dp), intent(in) :: v(:)
integer :: n
n = count(.not. is_nan(v))
if (n == 0) then
   m = nan()
else
   m = sum(v, mask=.not. is_nan(v))/n
end if
end function nan_mean

pure real(kind=dp) function nan_std(v) result(s)
real(kind=dp), intent(in) :: v(:)
integer :: n
real(kind=dp) :: m
n = count(.not. is_nan(v))
if (n < 2) then
   s = nan()
else
   m = sum(v, mask=.not. is_nan(v))/n
   s = sqrt(sum((v - m)**2, mask=.not. is_nan(v))/(n - 1))
end if
end function nan_std

!> pandas skew (adjusted Fisher-Pearson) of the non-NaN values
real(kind=dp) function nan_skew(v) result(s)
real(kind=dp), intent(in) :: v(:)
real(kind=dp), allocatable :: w(:)
w = pack(v, .not. is_nan(v))
if (size(w) < 3) then
   s = nan()
else
   s = skew(w, bias=.false.)
end if
end function nan_skew

!> pandas kurt (bias-corrected excess kurtosis) of the non-NaN values
real(kind=dp) function nan_kurt(v) result(s)
real(kind=dp), intent(in) :: v(:)
real(kind=dp), allocatable :: w(:)
w = pack(v, .not. is_nan(v))
if (size(w) < 4) then
   s = nan()
else
   s = kurtosis(w, bias=.false., fisher=.true.)
end if
end function nan_kurt

!-----------------------------------------------------------------------------
! returns and prices
!-----------------------------------------------------------------------------

!> simple returns p(t)/p(t-1) - 1 (NaN at the first date)
function to_returns(x) result(r)
type(tseries), intent(in) :: x
type(tseries) :: r
integer :: n
r = x
n = n_obs(x)
if (n == 0) return
r%values(1) = nan()
if (n > 1) r%values(2:) = x%values(2:)/x%values(1:n - 1) - 1.0_dp
end function to_returns

!> log returns log(p(t)/p(t-1))
function to_log_returns(x) result(r)
type(tseries), intent(in) :: x
type(tseries) :: r
integer :: n
r = x
n = n_obs(x)
if (n == 0) return
r%values(1) = nan()
if (n > 1) r%values(2:) = log(x%values(2:)/x%values(1:n - 1))
end function to_log_returns

!> the date one period of the frequency of dates before d: the previous date of the
!> inferred frequency, else d minus the first spacing, else d - 1 day
integer function previous_date(dates, d) result(p)
integer, intent(in) :: dates(:), d
character(len=:), allocatable :: f
integer, allocatable :: r(:)
integer :: k, ios
f = ''
if (size(dates) >= 3) f = infer_freq_(dates)
if (len(f) > 0) then
   if (f == 'D') then
      p = d - 1
   else if (f(len(f):len(f)) == 'D' .and. verify(f(1:len(f) - 1), '0123456789') == 0) then
      read (f(1:len(f) - 1), *, iostat=ios) k
      p = d - k
   else
      r = date_range(d - 4000, d - 1, f)
      p = r(size(r))
   end if
else if (size(dates) > 1) then
   p = d - (dates(2) - dates(1))
else
   p = d - 1
end if
end function previous_date

!> price index from returns, starting at start (100 by default); NaN returns count
!> as zero. Unless the first return is NaN, a starting date is prepended.
function to_price_index(returns, start) result(p)
type(tseries), intent(in) :: returns
real(kind=dp), intent(in), optional :: start
type(tseries) :: p
real(kind=dp) :: s, acc
integer :: i, n
s = 100.0_dp
if (present(start)) s = start
n = n_obs(returns)
p = returns
acc = s
do i = 1, n
   if (.not. is_nan(returns%values(i))) acc = acc*(1.0_dp + returns%values(i))
   p%values(i) = acc
end do
if (n == 0) return
if (is_nan(returns%values(1))) return
p%dates = [previous_date(returns%dates, returns%dates(1)), returns%dates]
p%values = [s, p%values]
end function to_price_index

!> prices divided by their first valid value, times value (100 by default)
function rebase(x, value) result(y)
type(tseries), intent(in) :: x
real(kind=dp), intent(in), optional :: value
type(tseries) :: y
real(kind=dp) :: v
real(kind=dp), allocatable :: b(:)
v = 100.0_dp
if (present(value)) v = value
y = x
if (n_obs(x) == 0) return
b = bfill(x%values)
y%values = x%values/b(1)*v
end function rebase

!> drawdown from the running maximum of the (forward-filled) prices
function to_drawdown_series(x) result(dd)
type(tseries), intent(in) :: x
type(tseries) :: dd
real(kind=dp) :: peak
integer :: i
dd = x
dd%values = ffill(x%values)
peak = nan()
do i = 1, n_obs(x)
   if (.not. is_nan(dd%values(i))) then
      if (is_nan(peak)) then
         peak = dd%values(i)
      else
         peak = max(peak, dd%values(i))
      end if
   end if
   dd%values(i) = dd%values(i)/peak - 1.0_dp
end do
end function to_drawdown_series

!> maximum drawdown (a negative fraction)
real(kind=dp) function calc_max_drawdown(x) result(m)
type(tseries), intent(in) :: x
real(kind=dp) :: peak, r
integer :: i
peak = nan()
m = nan()
do i = 1, n_obs(x)
   if (is_nan(x%values(i))) cycle
   if (is_nan(peak)) then
      peak = x%values(i)
   else
      peak = max(peak, x%values(i))
   end if
   r = x%values(i)/peak
   if (is_nan(m)) then
      m = r
   else
      m = min(m, r)
   end if
end do
m = m - 1.0_dp
end function calc_max_drawdown

!> the drawdown episodes of a drawdown series: from the first date below zero to
!> the date of recovery (or the last date), with the minimum and the length in days
function drawdown_details(drawdown) result(ep)
type(tseries), intent(in) :: drawdown
type(drawdown_episodes) :: ep
integer, allocatable :: st(:), en(:)
real(kind=dp), allocatable :: v(:)
integer, allocatable :: d(:)
integer :: n, i, k, first, ns
logical, allocatable :: zero(:)
n = n_obs(drawdown)
first = 1
if (n > 0) then
   if (is_nan(drawdown%values(1))) then
      first = first_valid(drawdown)
      if (first == 0) then
         allocate (ep%start(0), ep%end(0), ep%length(0), ep%drawdown(0))
         return
      end if
   end if
end if
v = drawdown%values(first:)
d = drawdown%dates(first:)
n = size(v)
zero = v == 0.0_dp
allocate (st(0), en(0))
do i = 2, n
   ! start: not zero after zero (NaN compares false)
   if (.not. zero(i) .and. zero(i - 1)) st = [st, i]
   if (zero(i) .and. .not. zero(i - 1)) en = [en, i]
end do
if (n > 0) then
   if (.not. is_nan(v(1)) .and. v(1) < 0.0_dp) st = [1, st]
end if
if (size(st) == 0) then
   allocate (ep%start(0), ep%end(0), ep%length(0), ep%drawdown(0))
   return
end if
if (size(en) == 0) en = [n]
if (st(1) > en(1)) st = [1, st]
if (st(size(st)) > en(size(en))) en = [en, n]
ns = size(st)
allocate (ep%start(ns), ep%end(ns), ep%length(ns), ep%drawdown(ns))
do k = 1, ns
   ep%start(k) = d(st(k))
   ep%end(k) = d(en(k))
   ep%length(k) = d(en(k)) - d(st(k))
   if (st(k) <= en(k)) then
      if (all(is_nan(v(st(k):en(k))))) then
         ep%drawdown(k) = nan()
      else
         ep%drawdown(k) = minval(v(st(k):en(k)), mask=.not. is_nan(v(st(k):en(k))))
      end if
   else
      ep%drawdown(k) = nan()
   end if
end do
end function drawdown_details

!> fraction of a year between two dates (days / 365.25)
pure real(kind=dp) function year_frac(start, end) result(y)
integer, intent(in) :: start, end
y = real(end - start, dp)/365.25_dp
end function year_frac

!> compound annual growth rate from the first to the last price (the first and last
!> valid prices if either end is NaN)
real(kind=dp) function calc_cagr(x) result(c)
type(tseries), intent(in) :: x
type(tseries) :: p
real(kind=dp) :: years
integer :: n
p = x
n = n_obs(p)
if (n > 1) then
   if (is_nan(p%values(1)) .or. is_nan(p%values(n))) then
      if (count(.not. is_nan(p%values)) >= 2) p = drop_nan(p)
   end if
end if
n = n_obs(p)
years = 0.0_dp
if (n > 1) years = year_frac(p%dates(1), p%dates(n))
if (years == 0.0_dp) then
   c = nan()
else
   c = (p%values(n)/p%values(1))**(1.0_dp/years) - 1.0_dp
end if
end function calc_cagr

!> total return from the first to the last (valid) price
real(kind=dp) function calc_total_return(x) result(t)
type(tseries), intent(in) :: x
type(tseries) :: p
integer :: n
p = x
n = n_obs(p)
if (n > 0) then
   if (is_nan(p%values(1)) .or. is_nan(p%values(n))) then
      if (count(.not. is_nan(p%values)) >= 2) p = drop_nan(p)
   end if
end if
n = n_obs(p)
t = p%values(n)/p%values(1) - 1.0_dp
end function calc_total_return

!> returns over periods of durations days, annualized: (1 + r)^(one_year/d) - 1
elemental real(kind=dp) function annualize(returns, durations, one_year) result(a)
real(kind=dp), intent(in) :: returns, durations
real(kind=dp), intent(in), optional :: one_year
real(kind=dp) :: y
y = 365.0_dp
if (present(one_year)) y = one_year
a = (1.0_dp + returns)**(1.0_dp/(durations/y)) - 1.0_dp
end function annualize

!> per-period return of an annual rate: (1 + r)^(1/nperiods) - 1
elemental real(kind=dp) function deannualize(returns, nperiods) result(d)
real(kind=dp), intent(in) :: returns, nperiods
d = (1.0_dp + returns)**(1.0_dp/nperiods) - 1.0_dp
end function deannualize

!> the frequency of the dates as pandas infers it ('' if irregular)
function infer_freq(dates) result(f)
integer, intent(in) :: dates(:)
character(len=:), allocatable :: f
f = ''
if (size(dates) >= 3) f = infer_freq_(dates)
end function infer_freq

!> periods per year of the inferred frequency of the dates (NaN if irregular):
!> 252 (annualization_factor) for days and business days, 52 for weeks, 12 for
!> months, 4 for quarters, 1 for years, divided by a multiple such as 2W
real(kind=dp) function infer_nperiods(dates, annualization_factor) result(np_)
integer, intent(in) :: dates(:)
integer, intent(in), optional :: annualization_factor
character(len=:), allocatable :: f, code
integer :: af, k, num, ios
af = trading_days_per_year
if (present(annualization_factor)) af = annualization_factor
np_ = nan()
f = infer_freq(dates)
if (len(f) == 0) return
k = 1
do while (k <= len(f))
   if (index('0123456789', f(k:k)) == 0) exit
   k = k + 1
end do
num = 0
if (k > 1) read (f(1:k - 1), *, iostat=ios) num
code = f(k:)
if (index(code, '-') > 0) code = code(1:index(code, '-') - 1)
if (len(code) > 1) then
   if (code(1:1) == 'B' .and. index('MQYA', code(2:2)) > 0) code = code(2:)
end if
if (len(code) == 2) then
   if (index('ES', code(2:2)) > 0 .and. index('MQYA', code(1:1)) > 0) code = code(1:1)
end if
select case (code)
case ('Y', 'A'); np_ = 1
case ('Q'); np_ = 4
case ('M'); np_ = 12
case ('W'); np_ = 52
case ('D', 'B', 'C'); np_ = af
case ('H'); np_ = af*24
case default; return
end select
if (k > 1) then
   if (num == 0) then
      np_ = nan()
   else
      np_ = np_/abs(num)
   end if
end if
end function infer_nperiods

!> returns minus a risk-free rate: an annual rate deannualized with nperiods (or
!> the inferred frequency), or a series of per-period rates (aligned on dates)
function to_excess_returns(returns, rf, nperiods, rf_series) result(er)
type(tseries), intent(in) :: returns
real(kind=dp), intent(in), optional :: rf, nperiods
type(tseries), intent(in), optional :: rf_series
type(tseries) :: er, r
real(kind=dp) :: npd, rate
er = returns
if (present(rf_series)) then
   r = reindex(rf_series, returns%dates, nan())
   er%values = returns%values - r%values
   return
end if
rate = 0.0_dp
if (present(rf)) rate = rf
npd = nan()
if (present(nperiods)) then
   npd = nperiods
else
   npd = infer_nperiods(returns%dates)
end if
if (.not. is_nan(npd)) then
   er%values = returns%values - deannualize(rate, npd)
else
   er%values = returns%values - rate
end if
end function to_excess_returns

!> Sharpe ratio of excess returns: mean/std (NaN without dispersion), times
!> sqrt(nperiods) if annualized
real(kind=dp) function sharpe_of(er, nperiods, annualize_) result(s)
real(kind=dp), intent(in) :: er(:)
real(kind=dp), intent(in) :: nperiods
logical, intent(in), optional :: annualize_
real(kind=dp) :: sd, mx, mn, spread, tol
logical :: ann
ann = .true.
if (present(annualize_)) ann = annualize_
if (ann .and. is_nan(nperiods)) call ffn_error('Cannot infer return frequency. Pass nperiods '// &
   'or set annualize=False.')
sd = nan_std(er)
if (count(.not. is_nan(er)) == 0) then
   sd = nan()
else
   mx = maxval(er, mask=.not. is_nan(er))
   mn = minval(er, mask=.not. is_nan(er))
   spread = mx - mn
   tol = 4.0_dp*epsilon(1.0_dp)
   if (spread <= tol*abs(mx) .or. spread <= tol*abs(mn)) sd = nan()
end if
s = nan_mean(er)/sd
if (ann) s = s*sqrt(nperiods)
end function sharpe_of

!> Sortino ratio of excess returns: mean over the root mean square of the
!> negative parts, times sqrt(nperiods) if annualized
real(kind=dp) function sortino_of(er, nperiods, annualize_) result(s)
real(kind=dp), intent(in) :: er(:)
real(kind=dp), intent(in) :: nperiods
logical, intent(in), optional :: annualize_
real(kind=dp) :: dd, neg(size(er))
logical :: ann
ann = .true.
if (present(annualize_)) ann = annualize_
if (ann .and. is_nan(nperiods)) call ffn_error('Cannot infer return frequency. Pass nperiods '// &
   'or set annualize=False.')
neg = er ! NaN values stay NaN (Fortran min would return 0 for them) and are skipped
where (.not. is_nan(er)) neg = min(er, 0.0_dp)**2
dd = sqrt(nan_mean(neg))
s = nan_mean(er)/dd
if (ann) s = s*sqrt(nperiods)
end function sortino_of

!> Sharpe ratio of returns over an annual risk-free rate rf (0 by default)
real(kind=dp) function calc_sharpe(returns, rf, nperiods, annualize_) result(s)
type(tseries), intent(in) :: returns
real(kind=dp), intent(in), optional :: rf, nperiods
logical, intent(in), optional :: annualize_
type(tseries) :: er
real(kind=dp) :: npd
if (present(nperiods)) then
   npd = nperiods
else
   npd = infer_nperiods(returns%dates)
end if
if (present(rf)) then
   if (rf /= 0.0_dp .and. is_nan(npd)) call ffn_error('Must provide nperiods if rf != 0')
end if
er = to_excess_returns(returns, rf, npd)
s = sharpe_of(er%values, npd, annualize_)
end function calc_sharpe

!> the Sharpe ratio without a risk-free rate
real(kind=dp) function calc_risk_return_ratio(returns, nperiods, annualize_) result(s)
type(tseries), intent(in) :: returns
real(kind=dp), intent(in), optional :: nperiods
logical, intent(in), optional :: annualize_
s = calc_sharpe(returns, 0.0_dp, nperiods, annualize_)
end function calc_risk_return_ratio

!> Sortino ratio of returns over an annual risk-free rate rf (0 by default)
real(kind=dp) function calc_sortino_ratio(returns, rf, nperiods, annualize_) result(s)
type(tseries), intent(in) :: returns
real(kind=dp), intent(in), optional :: rf, nperiods
logical, intent(in), optional :: annualize_
type(tseries) :: er
real(kind=dp) :: npd
if (present(nperiods)) then
   npd = nperiods
else
   npd = infer_nperiods(returns%dates)
end if
if (present(rf)) then
   if (rf /= 0.0_dp .and. is_nan(npd)) &
      call ffn_error('nperiods must be set or inferable if rf is a non-zero scalar')
end if
er = to_excess_returns(returns, rf, npd)
s = sortino_of(er%values, npd, annualize_)
end function calc_sortino_ratio

!> CAGR over the absolute maximum drawdown
real(kind=dp) function calc_calmar_ratio(prices) result(c)
type(tseries), intent(in) :: prices
c = calc_cagr(prices)
if (is_nan(c)) return
c = c/abs(calc_max_drawdown(prices))
end function calc_calmar_ratio

!> information ratio: mean over standard deviation of the active returns (0 if
!> they do not vary beyond rounding)
real(kind=dp) function calc_information_ratio(returns, benchmark_returns) result(ir)
type(tseries), intent(in) :: returns, benchmark_returns
real(kind=dp), allocatable :: d(:), bound(:)
type(tseries) :: b
real(kind=dp) :: sd, spread, eps
b = reindex(benchmark_returns, returns%dates, nan())
d = returns%values - b%values
eps = 4.0_dp*epsilon(1.0_dp)
bound = abs(returns%values*eps) + abs(b%values*eps)
sd = nan_std(d)
if (count(.not. is_nan(d)) == 0) then
   spread = -huge(1.0_dp)
else
   spread = maxval(d, mask=.not. is_nan(d)) - minval(d, mask=.not. is_nan(d))
end if
if (is_nan(sd) .or. sd == 0.0_dp) then
   ir = 0.0_dp
else if (spread <= max(0.0_dp, maxval(bound, mask=.not. is_nan(d)))) then
   ir = 0.0_dp
else
   ir = nan_mean(d)/sd
end if
end function calc_information_ratio

!> probabilistic momentum: the probability, from a t distribution, that returns
!> outperform other_returns
real(kind=dp) function calc_prob_mom(returns, other_returns) result(p)
type(tseries), intent(in) :: returns, other_returns
type(tseries) :: b
integer :: n
real(kind=dp) :: ir
b = reindex(other_returns, returns%dates, nan())
n = count(.not. is_nan(returns%values - b%values))
ir = calc_information_ratio(returns, other_returns)
p = t_cdf(ir*sqrt(real(n, dp)), real(n - 1, dp))
end function calc_prob_mom

!> ulcer index: root mean square of the percentage drawdowns
real(kind=dp) function to_ulcer_index(prices) result(u)
type(tseries), intent(in) :: prices
type(tseries) :: dd
dd = to_drawdown_series(prices)
u = sqrt(nan_mean((dd%values*100.0_dp)**2))
end function to_ulcer_index

!> pain index: mean absolute percentage drawdown
real(kind=dp) function to_pain_index(prices) result(p)
type(tseries), intent(in) :: prices
type(tseries) :: dd
dd = to_drawdown_series(prices)
p = nan_mean(abs(dd%values*100.0_dp))
end function to_pain_index

!> annual return in excess of rf (an annual rate, or per-period rates)
real(kind=dp) function annual_excess_return(prices, rf, rf_series) result(a)
type(tseries), intent(in) :: prices
real(kind=dp), intent(in), optional :: rf
type(tseries), intent(in), optional :: rf_series
type(tseries) :: col, r
real(kind=dp) :: years, annual_rf
integer :: n, k
col = drop_nan(prices)
n = n_obs(col)
if (n < 2) then
   a = nan()
   return
end if
years = year_frac(col%dates(1), col%dates(n))
if (years == 0.0_dp) then
   a = nan()
   return
end if
a = (col%values(n)/col%values(1))**(1.0_dp/years) - 1.0_dp
if (present(rf_series)) then
   r = reindex(rf_series, prices%dates, nan())
   k = n_obs(prices) - n + 2
   if (any(is_nan(r%values(k:)))) then
      a = nan()
      return
   end if
   annual_rf = product(1.0_dp + r%values(k:))**(1.0_dp/years) - 1.0_dp
else
   annual_rf = 0.0_dp
   if (present(rf)) annual_rf = rf
end if
a = a - annual_rf
end function annual_excess_return

!> ulcer performance index: annual excess return (percent) over the ulcer index
real(kind=dp) function to_ulcer_performance_index(prices, rf, rf_series) result(u)
type(tseries), intent(in) :: prices
real(kind=dp), intent(in), optional :: rf
type(tseries), intent(in), optional :: rf_series
type(tseries) :: p
p = prices
p%values = ffill(prices%values)
u = annual_excess_return(p, rf, rf_series)*100.0_dp/to_ulcer_index(p)
end function to_ulcer_performance_index

!> pain ratio: annual excess return (percent) over the pain index
real(kind=dp) function to_pain_ratio(prices, rf, rf_series) result(u)
type(tseries), intent(in) :: prices
real(kind=dp), intent(in), optional :: rf
type(tseries), intent(in), optional :: rf_series
type(tseries) :: p
p = prices
p%values = ffill(prices%values)
u = annual_excess_return(p, rf, rf_series)*100.0_dp/to_pain_index(p)
end function to_pain_ratio

!-----------------------------------------------------------------------------
! sampling by period
!-----------------------------------------------------------------------------

!> the end of the period ('W' week ending Sunday, 'ME' month, 'QE' quarter, 'YE'
!> year) containing d
elemental integer function period_end_date(d, period) result(e)
integer, intent(in) :: d
character(len=*), intent(in) :: period
integer :: y, m, dd
call date_to_ymd(d, y, m, dd)
select case (period)
case ('W')
   e = d + (6 - weekday(d))
case ('QE')
   m = 3*((m - 1)/3) + 3
   e = ymd_to_date(y, m, days_in_month(y, m))
case ('YE')
   e = ymd_to_date(y, 12, days_in_month(y, 12))
case default
   e = ymd_to_date(y, m, days_in_month(y, m))
end select
end function period_end_date

!> the last non-NaN value in each period (pandas resample(period).last()),
!> labelled with the period ends, from the period of the first date to that of
!> the last (NaN for periods without a value)
function resample_last(x, period) result(y)
type(tseries), intent(in) :: x
character(len=*), intent(in) :: period
type(tseries) :: y
integer, allocatable :: ends(:)
integer :: e, i, k, n
n = n_obs(x)
if (n == 0) then
   y = empty_series()
   return
end if
allocate (ends(0))
e = period_end_date(x%dates(1), period)
do
   ends = [ends, e]
   if (e >= x%dates(n)) exit
   e = period_end_date(e + 1, period)
end do
y%dates = ends
allocate (y%values(size(ends)))
y%values = nan()
k = 1
do i = 1, n
   do while (ends(k) < x%dates(i))
      k = k + 1
   end do
   if (.not. is_nan(x%values(i))) y%values(k) = x%values(i)
end do
if (allocated(x%name)) y%name = x%name
end function resample_last

!> the observations on the last date on or before each period end of freq
!> ('ME', 'QE', 'YE', 'W'; the dates of the observations are kept), as ffn
!> asfreq_actual with forward filling
function asfreq_actual(x, freq) result(y)
type(tseries), intent(in) :: x
character(len=*), intent(in) :: freq
type(tseries) :: y
integer, allocatable :: ends(:), pos(:)
integer :: e, i, n
n = n_obs(x)
if (n == 0) then
   y = empty_series()
   return
end if
allocate (ends(0))
e = period_end_date(x%dates(1), freq)
if (e /= x%dates(1) .and. e > x%dates(n)) then
   y = empty_series()
   return
end if
do while (e <= x%dates(n))
   ends = [ends, e]
   e = period_end_date(e + 1, freq)
end do
allocate (pos(size(ends)))
do i = 1, size(ends)
   pos(i) = searchsorted_right(x%dates, ends(i))
end do
y%dates = x%dates(pos)
y%values = x%values(pos)
if (allocated(x%name)) y%name = x%name
end function asfreq_actual

!> month-end observations (asfreq_actual with 'ME')
function to_monthly(x) result(y)
type(tseries), intent(in) :: x
type(tseries) :: y
y = asfreq_actual(x, 'ME')
end function to_monthly

!-----------------------------------------------------------------------------
! transformations
!-----------------------------------------------------------------------------

!> limit the lowest and highest fraction limits of the non-NaN values to the
!> nearest remaining values (scipy.stats.mstats.winsorize, inclusive)
function winsorize(x, limits) result(y)
type(tseries), intent(in) :: x
real(kind=dp), intent(in), optional :: limits
type(tseries) :: y
real(kind=dp), allocatable :: v(:), s(:)
real(kind=dp) :: lim, lo, hi
integer :: n, lowidx, upidx
lim = 0.01_dp
if (present(limits)) lim = limits
y = x
v = pack(x%values, .not. is_nan(x%values))
n = size(v)
if (n == 0) return
s = sort_real(v)
lowidx = int(lim*n)
upidx = n - int(n*lim)
lo = s(min(lowidx + 1, n))
hi = s(max(upidx, 1))
where (.not. is_nan(y%values))
   y%values = max(lo, min(hi, y%values))
end where
end function winsorize

!> map the values linearly so that their minimum and maximum become min_ and max_
function rescale(x, min_, max_) result(y)
type(tseries), intent(in) :: x
real(kind=dp), intent(in), optional :: min_, max_
type(tseries) :: y
real(kind=dp) :: a, b, lo, hi
a = 0.0_dp
b = 1.0_dp
if (present(min_)) a = min_
if (present(max_)) b = max_
y = x
lo = minval(x%values)
hi = maxval(x%values)
if (hi == lo) then
   y%values = a
else
   y%values = a + (x%values - lo)*(b - a)/(hi - lo)
end if
end function rescale

!> fn applied to each window of `window` observations (NaN before the first full
!> window)
function rollapply(x, window, fn) result(y)
type(tseries), intent(in) :: x
integer, intent(in) :: window
procedure(series_function) :: fn
type(tseries) :: y, w
integer :: i
y = x
y%values = nan()
if (window > n_obs(x)) return
do i = window, n_obs(x)
   w%dates = x%dates(i - window + 1:i)
   w%values = x%values(i - window + 1:i)
   y%values(i) = fn(w)
end do
end function rollapply

!> number of observations required for an offset of days calendar days, with
!> 69% of days trading days (ffn get_num_days_required); period 'd', 'm' or 'y'
real(kind=dp) function get_num_days_required(offset_days, period, perc_required, &
   annualization_factor) result(req)
integer, intent(in) :: offset_days
character(len=*), intent(in), optional :: period
real(kind=dp), intent(in), optional :: perc_required
integer, intent(in), optional :: annualization_factor
real(kind=dp) :: days, perc
character(len=:), allocatable :: p
integer :: af
p = 'd'
if (present(period)) p = period
perc = 0.9_dp
if (present(perc_required)) perc = perc_required
af = trading_days_per_year
if (present(annualization_factor)) af = annualization_factor
days = offset_days*0.69_dp
select case (p)
case ('d'); req = days*perc
case ('m'); req = (days/20.0_dp)*perc
case ('y'); req = (days/af)*perc
case default
   call ffn_error('period not supported. Supported periods are d, m, y')
end select
end function get_num_days_required

!> ascending sort (merge sort)
pure function sort_real(v) result(s)
real(kind=dp), intent(in) :: v(:)
real(kind=dp) :: s(size(v))
real(kind=dp) :: t(size(v))
s = v
call msort(s, t, 1, size(v))
contains
pure recursive subroutine msort(a, w, lo, hi)
real(kind=dp), intent(inout) :: a(:), w(:)
integer, intent(in) :: lo, hi
integer :: mid, i, j, k
if (hi <= lo) return
mid = (lo + hi)/2
call msort(a, w, lo, mid)
call msort(a, w, mid + 1, hi)
i = lo; j = mid + 1; k = lo
do while (i <= mid .and. j <= hi)
   if (a(j) < a(i)) then
      w(k) = a(j); j = j + 1
   else
      w(k) = a(i); i = i + 1
   end if
   k = k + 1
end do
do while (i <= mid)
   w(k) = a(i); i = i + 1; k = k + 1
end do
do while (j <= hi)
   w(k) = a(j); j = j + 1; k = k + 1
end do
a(lo:hi) = w(lo:hi)
end subroutine msort
end function sort_real

end module fffn_core
